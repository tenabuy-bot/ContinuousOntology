// Lean compiler output
// Module: ContinuousOntology.P5_Anomalies
// Imports: public import Init public meta import Init public import ContinuousOntology.OrderedField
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
lean_object* lean_nat_sub(lean_object*, lean_object*);
lean_object* lean_nat_mul(lean_object*, lean_object*);
lean_object* lean_nat_shiftr(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P5_ckmCPPhases(lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P5_ckmCPPhases___boxed(lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P5_ckmCPPhases(lean_object* v_Ng_1_){
_start:
{
lean_object* v___x_2_; lean_object* v___x_3_; lean_object* v___x_4_; lean_object* v___x_5_; lean_object* v___x_6_; lean_object* v___x_7_; 
v___x_2_ = lean_unsigned_to_nat(1u);
v___x_3_ = lean_nat_sub(v_Ng_1_, v___x_2_);
v___x_4_ = lean_unsigned_to_nat(2u);
v___x_5_ = lean_nat_sub(v_Ng_1_, v___x_4_);
v___x_6_ = lean_nat_mul(v___x_3_, v___x_5_);
lean_dec(v___x_5_);
lean_dec(v___x_3_);
v___x_7_ = lean_nat_shiftr(v___x_6_, v___x_2_);
lean_dec(v___x_6_);
return v___x_7_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P5_ckmCPPhases___boxed(lean_object* v_Ng_8_){
_start:
{
lean_object* v_res_9_; 
v_res_9_ = lp_ContinuousOntology_ContinuousOntology_P5_ckmCPPhases(v_Ng_8_);
lean_dec(v_Ng_8_);
return v_res_9_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_OrderedField(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_P5__Anomalies(uint8_t builtin) {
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
return lean_io_result_mk_ok(lean_box(0));
}
#ifdef __cplusplus
}
#endif
