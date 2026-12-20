/**
 * TRMM hook
 * ---------
 * Hook targets:
 *   - cublas{S,D,C,Z}trmm_v2
 *   - cublas{S,D,C,Z}trmm_v2_64
 *
 * Notes:
 *   - cublas{S,D,C,Z}trmm and cublas{S,D,C,Z}trmm_64 are not defined here
 *     because the v2 variants are used when v2 exists.
 */
#include "common.hpp"

namespace {

template <typename T> struct HookScalarIsComplex {
    static constexpr bool value = false;
};
template <> struct HookScalarIsComplex<cuFloatComplex> {
    static constexpr bool value = true;
};
template <> struct HookScalarIsComplex<cuDoubleComplex> {
    static constexpr bool value = true;
};

static inline bool is_valid_side(const cublasSideMode_t side) {
    return side == CUBLAS_SIDE_LEFT || side == CUBLAS_SIDE_RIGHT;
}

static inline bool is_valid_uplo(const cublasFillMode_t uplo) {
    return uplo == CUBLAS_FILL_MODE_UPPER || uplo == CUBLAS_FILL_MODE_LOWER;
}

static inline bool is_valid_trmm_op(const cublasOperation_t trans) {
    return trans == CUBLAS_OP_N || trans == CUBLAS_OP_T || trans == CUBLAS_OP_C;
}

static inline bool is_valid_diag(const cublasDiagType_t diag) {
    return diag == CUBLAS_DIAG_NON_UNIT || diag == CUBLAS_DIAG_UNIT;
}

static inline int64_t trmm_order_A(const cublasSideMode_t side, const int64_t m, const int64_t n) {
    return (side == CUBLAS_SIDE_LEFT) ? m : n;
}

static inline int64_t trmm_lda_min(const cublasSideMode_t side, const int64_t m, const int64_t n) {
    return std::max<int64_t>(1, trmm_order_A(side, m, n));
}

static inline int64_t trmm_ldb_min(const int64_t m) {
    return std::max<int64_t>(1, m);
}

static inline int64_t trmm_ldc_min(const int64_t m) {
    return std::max<int64_t>(1, m);
}

static inline cublasStatus_t validate_trmm_params(
    const cublasHandle_t handle,
    const cublasSideMode_t side,
    const cublasFillMode_t uplo,
    const cublasOperation_t trans,
    const cublasDiagType_t diag,
    const int64_t m, const int64_t n,
    const void *alpha,
    const void *A, const int64_t lda,
    const void *B, const int64_t ldb,
    const void *C, const int64_t ldc //
) {
    if (!handle) return CUBLAS_STATUS_NOT_INITIALIZED;
    if (!is_valid_side(side) || !is_valid_uplo(uplo) || !is_valid_trmm_op(trans) || !is_valid_diag(diag)) {
        return CUBLAS_STATUS_INVALID_VALUE;
    }
    if (!alpha || !A || !B || !C) return CUBLAS_STATUS_INVALID_VALUE;
    if (m < 0 || n < 0) return CUBLAS_STATUS_INVALID_VALUE;
    if (lda < trmm_lda_min(side, m, n)) return CUBLAS_STATUS_INVALID_VALUE;
    if (ldb < trmm_ldb_min(m)) return CUBLAS_STATUS_INVALID_VALUE;
    if (ldc < trmm_ldc_min(m)) return CUBLAS_STATUS_INVALID_VALUE;
    return CUBLAS_STATUS_SUCCESS;
}

template <typename T>
static inline gemmul8::hook::ScaledOperandKey make_trmm_A_key(
    const void *A,
    int64_t order,
    int64_t lda,
    cublasSideMode_t side,
    cublasFillMode_t uplo,
    cublasOperation_t trans,
    cublasDiagType_t diag,
    int num_moduli,
    bool fastmode,
    gemmul8::Backend backend //
) {
    return gemmul8::hook::ScaledOperandKey{
        .ptr         = A,
        .rows        = static_cast<size_t>(order),
        .cols        = static_cast<size_t>(order),
        .ld          = static_cast<size_t>(lda),
        .op          = trans,
        .uplo        = uplo,
        .diag        = diag,
        .routine     = gemmul8::hook::hook_op_from_trmm_side(side),
        .matrix_kind = gemmul8::hook::MatrixKind::Triangular,
        .scalar_kind = gemmul8::hook::scalar_kind_v<T>,
        .backend     = backend,
        .num_moduli  = num_moduli,
        .fastmode    = fastmode,
    };
}

template <typename T>
static inline gemmul8::hook::ScaledOperandKey make_trmm_B_key(
    const void *B,
    int64_t m,
    int64_t n,
    int64_t ldb,
    cublasSideMode_t side,
    int num_moduli,
    bool fastmode,
    gemmul8::Backend backend //
) {
    return gemmul8::hook::ScaledOperandKey{
        .ptr         = B,
        .rows        = static_cast<size_t>(m),
        .cols        = static_cast<size_t>(n),
        .ld          = static_cast<size_t>(ldb),
        .op          = CUBLAS_OP_N,
        .uplo        = CUBLAS_FILL_MODE_FULL,
        .diag        = CUBLAS_DIAG_NON_UNIT,
        .routine     = gemmul8::hook::hook_op_from_trmm_side(side),
        .matrix_kind = gemmul8::hook::MatrixKind::General,
        .scalar_kind = gemmul8::hook::scalar_kind_v<T>,
        .backend     = backend,
        .num_moduli  = num_moduli,
        .fastmode    = fastmode,
    };
}

template <typename T> struct TrmmTraits;

#define DEFINE_TRMM_TRAITS(TYPE, GETENV_FN, SYM, SYM64)                                                 \
    template <> struct TrmmTraits<TYPE> {                                                               \
        static constexpr bool isComplex = HookScalarIsComplex<TYPE>::value;                             \
        static inline void get_env(gemmul8::hook::HookOp op, int &nm, bool &fm, bool &enA, bool &enB) { \
            gemmul8::hook::GETENV_FN(op, nm, fm, enA, enB);                                             \
        }                                                                                               \
        using Fn = cublasStatus_t (*)(                                                                  \
            cublasHandle_t, cublasSideMode_t, cublasFillMode_t, cublasOperation_t, cublasDiagType_t,    \
            int, int,                                                                                   \
            const TYPE *, const TYPE *, int,                                                            \
            const TYPE *, int,                                                                          \
            TYPE *, int);                                                                               \
        using Fn64 = cublasStatus_t (*)(                                                                \
            cublasHandle_t, cublasSideMode_t, cublasFillMode_t, cublasOperation_t, cublasDiagType_t,    \
            int64_t, int64_t,                                                                           \
            const TYPE *, const TYPE *, int64_t,                                                        \
            const TYPE *, int64_t,                                                                      \
            TYPE *, int64_t);                                                                           \
        static constexpr const char *sym    = STR(SYM);                                                 \
        static constexpr const char *sym_64 = STR(SYM64);                                               \
    };

DEFINE_TRMM_TRAITS(float, get_env_s, cublasStrmm_v2, cublasStrmm_v2_64)
DEFINE_TRMM_TRAITS(double, get_env_d, cublasDtrmm_v2, cublasDtrmm_v2_64)
DEFINE_TRMM_TRAITS(cuFloatComplex, get_env_c, cublasCtrmm_v2, cublasCtrmm_v2_64)
DEFINE_TRMM_TRAITS(cuDoubleComplex, get_env_z, cublasZtrmm_v2, cublasZtrmm_v2_64)

#undef DEFINE_TRMM_TRAITS

template <typename T>
static inline typename TrmmTraits<T>::Fn real_trmm_v2() {
    using Fn     = typename TrmmTraits<T>::Fn;
    static Fn fn = gemmul8::hook::load_real<Fn>(TrmmTraits<T>::sym);
    return fn;
}

template <typename T>
static inline typename TrmmTraits<T>::Fn64 real_trmm_v2_64() {
    using Fn     = typename TrmmTraits<T>::Fn64;
    static Fn fn = gemmul8::hook::load_real<Fn>(TrmmTraits<T>::sym_64);
    return fn;
}

template <typename T>
static inline cublasStatus_t call_gemmul8_trmm(
    gemmul8::Backend backend,
    cublasHandle_t handle,
    gemmul8::hook::HandleState &hst,
    cublasSideMode_t side, cublasFillMode_t uplo,
    cublasOperation_t trans, cublasDiagType_t diag,
    int64_t m, int64_t n,
    const T *alpha,
    const T *A, int64_t lda,
    const T *B, int64_t ldb,
    T *C, int64_t ldc,
    int num_moduli, bool fastmode,
    void *workC, void *workA, void *workB,
    bool enable_skip_A, bool enable_skip_B,
    bool skip_A, bool skip_B,
    cudaStream_t stream //
) {
    if (backend == gemmul8::Backend::INT8) {
#if GEMMUL8_BUILD_INT8

        (void)gemmul8::trmm<T, gemmul8::Backend::INT8>(
            handle,
            side, uplo, trans, diag,
            static_cast<size_t>(m), static_cast<size_t>(n),
            alpha,
            A, static_cast<size_t>(lda),
            B, static_cast<size_t>(ldb),
            C, static_cast<size_t>(ldc),
            num_moduli, fastmode,
            workC, workA, workB,
            enable_skip_A, enable_skip_B,
            skip_A, skip_B);

        return CUBLAS_STATUS_SUCCESS;
#else
        return CUBLAS_STATUS_NOT_SUPPORTED;
#endif
    }
#if GEMMUL8_BUILD_FP8

    cublasLtHandle_t lt  = nullptr;
    cublasStatus_t st_lt = gemmul8::hook::ensure_lt_handle_locked(hst, &lt);
    if (st_lt != CUBLAS_STATUS_SUCCESS) return st_lt;

    (void)gemmul8::trmmLt<T, gemmul8::Backend::FP8>(
        lt,
        side, uplo, trans, diag,
        static_cast<size_t>(m), static_cast<size_t>(n),
        alpha,
        A, static_cast<size_t>(lda),
        B, static_cast<size_t>(ldb),
        C, static_cast<size_t>(ldc),
        num_moduli, fastmode,
        workC, workA, workB,
        enable_skip_A, enable_skip_B,
        skip_A, skip_B,
        stream);

    return CUBLAS_STATUS_SUCCESS;
#else
    return CUBLAS_STATUS_NOT_SUPPORTED;
#endif
}

template <typename T>
static inline size_t call_gemmul8_trmm_workSize(
    gemmul8::Backend backend,
    cublasSideMode_t side,
    int64_t m, int64_t n,
    int num_moduli,
    bool enable_skip_A, bool enable_skip_B,
    size_t *wA, size_t *wB,
    bool fastmode //
) {
    constexpr bool COMPLEX       = TrmmTraits<T>::isComplex;
    constexpr gemmul8::Func FUNC = gemmul8::Func::trmm;

    const size_t mm = static_cast<size_t>(m);
    const size_t nn = static_cast<size_t>(n);
    const size_t kk = static_cast<size_t>((side == CUBLAS_SIDE_LEFT) ? m : n);

    if (backend == gemmul8::Backend::INT8) {
#if GEMMUL8_BUILD_INT8
        constexpr gemmul8::Backend BACKEND = gemmul8::Backend::INT8;
        return gemmul8::workSize<COMPLEX, BACKEND, FUNC>(
            mm, nn, kk,
            num_moduli, enable_skip_A, enable_skip_B, wA, wB, fastmode);
#else
        return 0;
#endif
    } else {
#if GEMMUL8_BUILD_FP8
        constexpr gemmul8::Backend BACKEND = gemmul8::Backend::FP8;
        return gemmul8::workSize<COMPLEX, BACKEND, FUNC>(
            mm, nn, kk,
            num_moduli, enable_skip_A, enable_skip_B, wA, wB, fastmode);
#else
        return 0;
#endif
    }
}

template <typename T>
struct TrmmArgs {
    cublasHandle_t handle   = nullptr;
    cublasSideMode_t side   = CUBLAS_SIDE_LEFT;
    cublasFillMode_t uplo   = CUBLAS_FILL_MODE_UPPER;
    cublasOperation_t trans = CUBLAS_OP_N;
    cublasDiagType_t diag   = CUBLAS_DIAG_NON_UNIT;
    int64_t m               = 0;
    int64_t n               = 0;
    const T *alpha          = nullptr;
    const T *A              = nullptr;
    int64_t lda             = 0;
    const T *B              = nullptr;
    int64_t ldb             = 0;
    T *C                    = nullptr;
    int64_t ldc             = 0;
};

struct HookTrmmEnv {
    int num_moduli           = 0;
    bool fastmode            = false;
    bool enable_skipA        = false;
    bool enable_skipB        = false;
    gemmul8::Backend backend = gemmul8::Backend::INT8;
};

template <typename T>
static inline cublasStatus_t run_gemmul8_trmm_emulation(const TrmmArgs<T> &a, const HookTrmmEnv &env) {
    auto sp = gemmul8::hook::get_state(a.handle);
    std::lock_guard<std::mutex> lk(sp->mtx);

    gemmul8::hook::init_max_workspace();

    cudaStream_t stream      = 0;
    cublasStatus_t st_stream = cublasGetStream(a.handle, &stream);
    if (st_stream != CUBLAS_STATUS_SUCCESS) return st_stream;

    cublasStatus_t st_ord = gemmul8::hook::ensure_stream_ordered_locked(*sp, stream);
    if (st_ord != CUBLAS_STATUS_SUCCESS) return st_ord;

    const auto ws_config = gemmul8::hook::workspace_config(a.handle, env.enable_skipA, env.enable_skipB);

    size_t wsizeA      = 0;
    size_t wsizeB      = 0;
    const size_t wsize = call_gemmul8_trmm_workSize<T>(
        env.backend,
        a.side,
        a.m, a.n,
        env.num_moduli,
        ws_config.enable_skipA,
        ws_config.enable_skipB,
        &wsizeA, &wsizeB,
        env.fastmode);

    if (wsize < wsizeA + wsizeB) return CUBLAS_STATUS_INVALID_VALUE;

    const auto request = gemmul8::hook::workspace_request(ws_config, wsize, wsizeA, wsizeB);

    cublasStatus_t st = CUBLAS_STATUS_SUCCESS;

    if (ws_config.memory_saving) {
        st = gemmul8::hook::prepare_memory_saving_workspaces_locked(*sp, request, ws_config.limit, stream);
        if (st != CUBLAS_STATUS_SUCCESS) return st;
    }

    void *workA_raw = nullptr;
    void *workB_raw = nullptr;
    void *workC_raw = nullptr;

    st = gemmul8::hook::get_work_locked(*sp, sp->workA, sp->workA_size, request.workA, &workA_raw, "workA", stream);
    if (st != CUBLAS_STATUS_SUCCESS) return st;

    st = gemmul8::hook::get_work_locked(*sp, sp->workB, sp->workB_size, request.workB, &workB_raw, "workB", stream);
    if (st != CUBLAS_STATUS_SUCCESS) return st;

    st = gemmul8::hook::get_work_locked(*sp, sp->workC, sp->workC_size, request.workC, &workC_raw, "workC", stream);
    if (st != CUBLAS_STATUS_SUCCESS) return st;

    int8_t *workA = reinterpret_cast<int8_t *>(workA_raw);
    int8_t *workB = reinterpret_cast<int8_t *>(workB_raw);
    int8_t *workC = reinterpret_cast<int8_t *>(workC_raw);

    const int64_t orderA = trmm_order_A(a.side, a.m, a.n);

    const auto keyA = make_trmm_A_key<T>(
        a.A, orderA, a.lda, a.side, a.uplo, a.trans, a.diag,
        env.num_moduli, env.fastmode, env.backend);

    const auto keyB = make_trmm_B_key<T>(
        a.B, a.m, a.n, a.ldb, a.side,
        env.num_moduli, env.fastmode, env.backend);

    const bool skipA = gemmul8::hook::can_skip_scaled_operand_locked(*sp, keyA, workA, ws_config.enable_skipA);
    const bool skipB = gemmul8::hook::can_skip_scaled_operand_locked(*sp, keyB, workB, ws_config.enable_skipB);

    st = call_gemmul8_trmm<T>(
        env.backend,
        a.handle,
        *sp,
        a.side, a.uplo, a.trans, a.diag,
        a.m, a.n,
        a.alpha, a.A, a.lda, a.B, a.ldb,
        a.C, a.ldc,
        env.num_moduli, env.fastmode,
        reinterpret_cast<void *>(workC),
        reinterpret_cast<void *>(workA),
        reinterpret_cast<void *>(workB),
        ws_config.enable_skipA, ws_config.enable_skipB,
        skipA, skipB,
        stream);

    if (st != CUBLAS_STATUS_SUCCESS) return st;

    gemmul8::hook::update_scaled_operand_locked(*sp, keyA, workA, ws_config.enable_skipA);
    gemmul8::hook::update_scaled_operand_locked(*sp, keyB, workB, ws_config.enable_skipB);
    // In-place TRMM overwrites the input, even when this call used no cache buffers.
    if (a.B == a.C) gemmul8::hook::invalidate_scaled_operand_input_locked(*sp, a.B);

    return CUBLAS_STATUS_SUCCESS;
}

template <typename T, typename NativeCall>
static inline cublasStatus_t trmm_common_impl(
    cublasHandle_t handle,
    cublasSideMode_t side,
    cublasFillMode_t uplo,
    cublasOperation_t trans,
    cublasDiagType_t diag,
    int64_t m, int64_t n,
    const T *alpha,
    const T *A, int64_t lda,
    const T *B, int64_t ldb,
    T *C, int64_t ldc,
    NativeCall call_native //
) {
    if (!is_valid_side(side)) return CUBLAS_STATUS_INVALID_VALUE;

    const gemmul8::hook::HookOp OP = gemmul8::hook::hook_op_from_trmm_side(side);

    HookTrmmEnv env{};
    TrmmTraits<T>::get_env(OP, env.num_moduli, env.fastmode, env.enable_skipA, env.enable_skipB);
    env.backend = gemmul8::hook::requested_backend(OP);

    constexpr int num_moduli_min = 2;
    constexpr int num_moduli_max = gemmul8::hook::num_moduli_threshold<T>;
    if (!gemmul8::hook::backend_is_built(env.backend) ||
        env.num_moduli < num_moduli_min || num_moduli_max < env.num_moduli) {
        if (B == C) return gemmul8::hook::call_native_inplace(handle, B, m, n, call_native);
        return call_native();
    }

    if (m < 0 || n < 0) return CUBLAS_STATUS_INVALID_VALUE;
    if (m == 0 || n == 0) return CUBLAS_STATUS_SUCCESS;

    const cublasStatus_t st_param = validate_trmm_params(
        handle, side, uplo, trans, diag, m, n,
        alpha, A, lda, B, ldb, C, ldc);
    if (st_param != CUBLAS_STATUS_SUCCESS) return st_param;

    TrmmArgs<T> args{};
    args.handle = handle;
    args.side   = side;
    args.uplo   = uplo;
    args.trans  = trans;
    args.diag   = diag;
    args.m      = m;
    args.n      = n;
    args.alpha  = alpha;
    args.A      = A;
    args.lda    = lda;
    args.B      = B;
    args.ldb    = ldb;
    args.C      = C;
    args.ldc    = ldc;

    return run_gemmul8_trmm_emulation<T>(args, env);
}

template <typename T>
static inline cublasStatus_t trmm_v2_impl(
    cublasHandle_t handle,
    cublasSideMode_t side,
    cublasFillMode_t uplo,
    cublasOperation_t trans,
    cublasDiagType_t diag,
    int m, int n,
    const T *alpha,
    const T *A, int lda,
    const T *B, int ldb,
    T *C, int ldc //
) {
    auto call_native = [&]() -> cublasStatus_t {
        auto fn = real_trmm_v2<T>();
        if (!fn) return CUBLAS_STATUS_NOT_INITIALIZED;
        return fn(handle, side, uplo, trans, diag, m, n, alpha, A, lda, B, ldb, C, ldc);
    };

    return trmm_common_impl<T>(
        handle, side, uplo, trans, diag,
        m, n,
        alpha, A, lda,
        B, ldb,
        C, ldc,
        call_native);
}

template <typename T>
static inline cublasStatus_t trmm_v2_64_impl(
    cublasHandle_t handle,
    cublasSideMode_t side,
    cublasFillMode_t uplo,
    cublasOperation_t trans,
    cublasDiagType_t diag,
    int64_t m, int64_t n,
    const T *alpha,
    const T *A, int64_t lda,
    const T *B, int64_t ldb,
    T *C, int64_t ldc //
) {
    auto call_native = [&]() -> cublasStatus_t {
        auto fn = real_trmm_v2_64<T>();
        if (!fn) return CUBLAS_STATUS_NOT_INITIALIZED;
        return fn(handle, side, uplo, trans, diag, m, n, alpha, A, lda, B, ldb, C, ldc);
    };

    return trmm_common_impl<T>(
        handle, side, uplo, trans, diag,
        m, n,
        alpha, A, lda,
        B, ldb,
        C, ldc,
        call_native);
}

} // namespace

#define DEFINE_TRMM_V2_HOOK(NAME, TYPE)                                                                  \
    extern "C" cublasStatus_t NAME(                                                                      \
        cublasHandle_t handle,                                                                           \
        cublasSideMode_t side, cublasFillMode_t uplo, cublasOperation_t trans, cublasDiagType_t diag,    \
        int m, int n,                                                                                    \
        const TYPE *alpha,                                                                               \
        const TYPE *A, int lda,                                                                          \
        const TYPE *B, int ldb,                                                                          \
        TYPE *C, int ldc) {                                                                              \
        if (gemmul8::hook::inside_hook()) {                                                              \
            auto fn = real_trmm_v2<TYPE>();                                                              \
            if (!fn) return CUBLAS_STATUS_NOT_INITIALIZED;                                               \
            return fn(handle, side, uplo, trans, diag, m, n, alpha, A, lda, B, ldb, C, ldc);             \
        }                                                                                                \
        gemmul8::hook::HookGuard guard;                                                                  \
        return trmm_v2_impl<TYPE>(handle, side, uplo, trans, diag, m, n, alpha, A, lda, B, ldb, C, ldc); \
    }

#define DEFINE_TRMM_V2_64_HOOK(NAME, TYPE)                                                                  \
    extern "C" cublasStatus_t NAME(                                                                         \
        cublasHandle_t handle,                                                                              \
        cublasSideMode_t side, cublasFillMode_t uplo, cublasOperation_t trans, cublasDiagType_t diag,       \
        int64_t m, int64_t n,                                                                               \
        const TYPE *alpha,                                                                                  \
        const TYPE *A, int64_t lda,                                                                         \
        const TYPE *B, int64_t ldb,                                                                         \
        TYPE *C, int64_t ldc) {                                                                             \
        if (gemmul8::hook::inside_hook()) {                                                                 \
            auto fn = real_trmm_v2_64<TYPE>();                                                              \
            if (!fn) return CUBLAS_STATUS_NOT_INITIALIZED;                                                  \
            return fn(handle, side, uplo, trans, diag, m, n, alpha, A, lda, B, ldb, C, ldc);                \
        }                                                                                                   \
        gemmul8::hook::HookGuard guard;                                                                     \
        return trmm_v2_64_impl<TYPE>(handle, side, uplo, trans, diag, m, n, alpha, A, lda, B, ldb, C, ldc); \
    }

DEFINE_TRMM_V2_HOOK(cublasStrmm_v2, float)
DEFINE_TRMM_V2_HOOK(cublasDtrmm_v2, double)
DEFINE_TRMM_V2_HOOK(cublasCtrmm_v2, cuFloatComplex)
DEFINE_TRMM_V2_HOOK(cublasZtrmm_v2, cuDoubleComplex)

DEFINE_TRMM_V2_64_HOOK(cublasStrmm_v2_64, float)
DEFINE_TRMM_V2_64_HOOK(cublasDtrmm_v2_64, double)
DEFINE_TRMM_V2_64_HOOK(cublasCtrmm_v2_64, cuFloatComplex)
DEFINE_TRMM_V2_64_HOOK(cublasZtrmm_v2_64, cuDoubleComplex)

#undef DEFINE_TRMM_V2_HOOK
#undef DEFINE_TRMM_V2_64_HOOK
