#ifndef SMFLOW_C_API_H
#define SMFLOW_C_API_H

#include <stddef.h>
#include <stdint.h>

#if defined(_WIN32) && defined(SMFLOW_C_API_BUILD)
#define SMFLOW_C_API __declspec(dllexport)
#elif defined(_WIN32)
#define SMFLOW_C_API __declspec(dllimport)
#elif defined(__GNUC__)
#define SMFLOW_C_API __attribute__((visibility("default")))
#else
#define SMFLOW_C_API
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* v1 is a C ABI. Text is NUL-terminated UTF-8. Arrays are pointer/count
 * pairs. An empty array may use NULL. Names and indices are zero-based
 * where applicable. */
typedef struct smflow_v1_model smflow_v1_model;
typedef struct smflow_v1_result smflow_v1_result;
typedef struct smflow_v1_ir smflow_v1_ir;
typedef struct smflow_v1_compiled_fn smflow_v1_compiled_fn;
typedef struct smflow_v1_bound_fn smflow_v1_bound_fn;

/* Native row-function signatures matching smflow/plugin.h (`sm_row_fn`, `sm_points_fn`). */
typedef void (*smflow_v1_row_fn)(double time, const double* duration, int32_t count,
                                 const double* data, const double* params, double* out);
typedef void (*smflow_v1_points_fn)(const double* time, const double* duration, int32_t count,
                                    const double* data, const double* params, double* out);

enum {
  SMFLOW_V1_OK = 0,
  SMFLOW_V1_ERROR = 1,
  SMFLOW_V1_CANCELLED = 2,
  SMFLOW_V1_TIME = 1,
  SMFLOW_V1_DURATION = 2,
  SMFLOW_V1_INDIVIDUAL = 4
};

/* Called on the thread running solve, during tabulation. Return 0 on success.
 * The user pointer must stay alive for every solve that uses the function. */
typedef int32_t (*smflow_v1_eval)(void* user, double time, double duration, int32_t individual,
                                  double* value);
typedef int32_t (*smflow_v1_cancel)(void* user); /* nonzero requests cancellation */

typedef struct {
  double constant; /* used when evaluate is NULL */
  uint32_t axes;   /* bitmask of inputs read by evaluate */
  smflow_v1_eval evaluate;
  void* user;
} smflow_v1_function;

typedef struct {
  const char* from;
  const char* to;
  smflow_v1_function intensity;
} smflow_v1_transition;

typedef struct {
  const double* values;
  size_t count;
} smflow_v1_values;

typedef struct {
  const char* state;
  /* one value or one per individual */
  smflow_v1_values mass;
  smflow_v1_values duration;
} smflow_v1_initial;

enum {
  SMFLOW_V1_STATE_RATE,
  SMFLOW_V1_TRANSITION_LUMP,
  SMFLOW_V1_SCHEDULED_EVENT,
  SMFLOW_V1_DURATION_EVENT
};

typedef struct {
  const char* state;  /* source for a transition lump */
  const char* target; /* for transition lumps */
  smflow_v1_function amount;
  smflow_v1_values event;
  const char* shared_core;          /* optional named amount */
  const smflow_v1_function* weight; /* optional weight for a shared core; default 1 */
} smflow_v1_payment;

typedef struct {
  const char* name;
  int32_t kind;
  const smflow_v1_payment* payments;
  size_t count;
} smflow_v1_component;

typedef struct {
  const char* name;
  smflow_v1_function amount;
} smflow_v1_cashflow_core;

enum {
  SMFLOW_V1_OCCUPANCY,
  SMFLOW_V1_DENSITY_MARGINAL,
  SMFLOW_V1_DENSITY,
  SMFLOW_V1_POINT_MASS,
  SMFLOW_V1_COMPONENTS,
  SMFLOW_V1_TAIL,
  SMFLOW_V1_FULL
};
enum {
  SMFLOW_V1_RAW,
  SMFLOW_V1_RAW_ONE,
  SMFLOW_V1_GROUP,
  SMFLOW_V1_TOTAL,
  SMFLOW_V1_BY_STATE,
  SMFLOW_V1_BY_KIND
};
enum { SMFLOW_V1_PROBABILITY, SMFLOW_V1_CASHFLOW };

typedef struct {
  const char* name;
  int32_t kind; /* SMFLOW_V1_PROBABILITY or SMFLOW_V1_CASHFLOW */
  int32_t type; /* probability or view enum value, according to kind */
  const char* const* members;
  size_t member_count;
  int32_t cumulate;                 /* 0 streams, 1 sums over the horizon */
  const smflow_v1_function* weight; /* optional view weight; default 1 */
} smflow_v1_output;

typedef struct {
  int32_t set; /* 0 or 1 */
  double value;
} smflow_v1_limit;

typedef struct {
  int32_t horizon;
  int32_t steps_per_unit;
  int32_t record_every; /* in solver steps */
  int32_t individuals;
  int32_t threads;
  smflow_v1_limit probability_limit;
  smflow_v1_limit intensity_limit;
  smflow_v1_limit payment_limit;
  const smflow_v1_initial* initial;
  size_t initial_count;
  const smflow_v1_component* cashflows;
  size_t cashflow_count;
  const smflow_v1_cashflow_core* cores;
  size_t core_count;
  const smflow_v1_output* outputs;
  size_t output_count; /* 0 requests occupancy */
  smflow_v1_cancel cancel;
  void* cancel_user;
} smflow_v1_request;

typedef struct {
  size_t states;
  size_t outputs;
  smflow_v1_values times;
  smflow_v1_values durations;
} smflow_v1_result_info;

typedef struct {
  const char* name;
  const int32_t* dimensions;
  size_t rank;
  smflow_v1_values data; /* column-major, first axis fastest */
} smflow_v1_array;

/* Preparation copies names and function descriptors. Solve borrows the
 * request while it runs. Handles created on success must be freed by this
 * ABI. On failure the out handle is set to NULL, and a supplied non-empty
 * message buffer receives a NUL-terminated error (possibly truncated). */
SMFLOW_C_API int32_t smflow_v1_prepare(const char* const* states, size_t state_count,
                                       const smflow_v1_transition* transitions,
                                       size_t transition_count, smflow_v1_model** out,
                                       char* message, size_t message_size);
SMFLOW_C_API int32_t smflow_v1_solve(const smflow_v1_model* model, const smflow_v1_request* request,
                                     smflow_v1_result** out, char* message, size_t message_size);
SMFLOW_C_API void smflow_v1_free_model(smflow_v1_model* model);
SMFLOW_C_API void smflow_v1_free_result(smflow_v1_result* result);

/* Returned pointers are valid until free_result. Lookup returns a null
 * pointer or zero on an invalid handle or index. No result values are copied. */
SMFLOW_C_API smflow_v1_result_info smflow_v1_info(const smflow_v1_result* result);
SMFLOW_C_API const char* smflow_v1_state(const smflow_v1_result* result, size_t state);
SMFLOW_C_API const char* smflow_v1_output_name(const smflow_v1_result* result, size_t output);
SMFLOW_C_API size_t smflow_v1_array_count(const smflow_v1_result* result, size_t output);
SMFLOW_C_API int32_t smflow_v1_get_array(const smflow_v1_result* result, size_t output,
                                         size_t array, smflow_v1_array* out);
SMFLOW_C_API const char* smflow_v1_axis(const smflow_v1_result* result, size_t output, size_t array,
                                        size_t axis);

/* Language-agnostic IR v2 graph construction and in-process JIT compilation.
 * Node builders return a zero-based node id on success, or -1 on error. */
SMFLOW_C_API int32_t smflow_v1_ir_create(smflow_v1_ir** out, char* message, size_t message_size);
SMFLOW_C_API void smflow_v1_ir_free(smflow_v1_ir* ir);
SMFLOW_C_API int32_t smflow_v1_ir_const(smflow_v1_ir* ir, double value);
SMFLOW_C_API int32_t smflow_v1_ir_leaf(smflow_v1_ir* ir, const char* name);
SMFLOW_C_API int32_t smflow_v1_ir_ext(smflow_v1_ir* ir, const char* name);
SMFLOW_C_API int32_t smflow_v1_ir_op(smflow_v1_ir* ir, const char* op, const int32_t* args,
                                     size_t arg_count);

/* Compile an IR node in process (AVX2+FMA machine code when available and
 * allow_jit != 0, else portable SIMD bytecode). Cached in the core LRU cache. */
SMFLOW_C_API int32_t smflow_v1_ir_compile(const smflow_v1_ir* ir, int32_t out_node,
                                          const char* const* data_names, size_t data_count,
                                          const char* const* param_names, size_t param_count,
                                          int32_t allow_jit, smflow_v1_compiled_fn** out,
                                          char* message, size_t message_size);
SMFLOW_C_API void smflow_v1_compiled_fn_free(smflow_v1_compiled_fn* fn);
SMFLOW_C_API int32_t smflow_v1_compiled_fn_is_jit(const smflow_v1_compiled_fn* fn);
SMFLOW_C_API int32_t smflow_v1_compiled_fn_eval_row(const smflow_v1_compiled_fn* fn, double time,
                                                    const double* duration, int32_t count,
                                                    const double* data, const double* const* params,
                                                    const size_t* param_lengths, size_t param_count,
                                                    double* out, char* message,
                                                    size_t message_size);

/* Bind an IR graph or native row function to covariate columns and parameters
 * for zero-callback use inside smflow_v1_transition / smflow_v1_payment /
 * smflow_v1_output. Wrap the handle with smflow_v1_bound_function(). */
SMFLOW_C_API int32_t smflow_v1_bind_ir(const smflow_v1_ir* ir, int32_t out_node,
                                       const char* const* data_names,
                                       const double* const* data_cols, size_t data_count,
                                       int32_t individuals, const char* const* param_names,
                                       const double* const* param_vals, const size_t* param_lengths,
                                       size_t param_count, int32_t allow_jit,
                                       smflow_v1_bound_fn** out, char* message,
                                       size_t message_size);
SMFLOW_C_API int32_t smflow_v1_bind_native(smflow_v1_row_fn row_fn, smflow_v1_points_fn points_fn,
                                           const double* x, size_t x_count, int32_t nx,
                                           const double* par, size_t par_count, uint32_t axes,
                                           smflow_v1_bound_fn** out, char* message,
                                           size_t message_size);
SMFLOW_C_API void smflow_v1_bound_fn_free(smflow_v1_bound_fn* fn);
SMFLOW_C_API smflow_v1_function smflow_v1_bound_function(const smflow_v1_bound_fn* fn);

/* Runtime capability strings (NUL-terminated UTF-8, valid for process lifetime). */
SMFLOW_C_API const char* smflow_v1_jit_arch(void);
SMFLOW_C_API const char* smflow_v1_simd_info(void);

#ifdef __cplusplus
}
#endif

#undef SMFLOW_C_API
#endif
