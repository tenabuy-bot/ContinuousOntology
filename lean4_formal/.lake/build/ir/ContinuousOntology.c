// Lean compiler output
// Module: ContinuousOntology
// Imports: public import Init public meta import Init public import ContinuousOntology.OrderedField public import ContinuousOntology.Axioms public import ContinuousOntology.P1_BDOperator public import ContinuousOntology.P2_CQJumpTradeoff public import ContinuousOntology.P4_DarkEnergyGSL public import ContinuousOntology.P5_Anomalies public import ContinuousOntology.P20_LocalTomography public import ContinuousOntology.P23_CausalPotentialCoherence public import ContinuousOntology.Models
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
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_OrderedField(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_Axioms(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P1__BDOperator(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P2__CQJumpTradeoff(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P4__DarkEnergyGSL(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P5__Anomalies(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P20__LocalTomography(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_P23__CausalPotentialCoherence(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_Models(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology(uint8_t builtin) {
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
res = initialize_ContinuousOntology_ContinuousOntology_OrderedField(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_Axioms(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P1__BDOperator(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P2__CQJumpTradeoff(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P4__DarkEnergyGSL(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P5__Anomalies(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P20__LocalTomography(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_P23__CausalPotentialCoherence(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
res = initialize_ContinuousOntology_ContinuousOntology_Models(builtin);
if (lean_io_result_is_error(res)) return res;
lean_dec_ref(res);
return lean_io_result_mk_ok(lean_box(0));
}
#ifdef __cplusplus
}
#endif
