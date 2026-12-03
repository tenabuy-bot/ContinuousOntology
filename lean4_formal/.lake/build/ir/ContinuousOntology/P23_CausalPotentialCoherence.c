// Lean compiler output
// Module: ContinuousOntology.P23_CausalPotentialCoherence
// Imports: public import Init public meta import Init public import ContinuousOntology.Axioms public import ContinuousOntology.P2_CQJumpTradeoff
#include <lean/lean.h>
#if defined(__clang__)
#pragma clang diagnostic ignored "-Wunused-parameter"
#pragma clang diagnostic ignored "-Wunused-label"
#elif defined(__GNUC__) && !defined(__CLANG__)
#pragma GCC diagnostic ignored "-Wunused-parameter"
#pragma GCC diagnostic ignored "-Wunused-label"
#pragma GCC diagnostic ignored "-Wunused-but-set-variable"
#endif
#ifdef __cplusplus
extern "C" {
#endif
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P23_diamond4;
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P23_diamond4(void){
_start:
{
lean_object* v___x_1_; 
v___x_1_ = lean_box(0);
return v___x_1_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_Axioms(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P2__CQJumpTradeoff(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_P23__CausalPotentialCoherence(uint8_t builtin) {
lean_object * res;
if (_G_initialized) return lean_io_result_mk_ok(lean_box(0));
_G_initialized = true;
lean_initialize_runtime_module();
res = initialize_Init(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_Init(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_Axioms(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P2__CQJumpTradeoff(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
lp_ContinuousOntology_ContinuousOntology_P23_diamond4 = _init_lp_ContinuousOntology_ContinuousOntology_P23_diamond4();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P23_diamond4);
return lean_io_result_mk_ok(lean_box(0));
}
#ifdef __cplusplus
}
#endif
