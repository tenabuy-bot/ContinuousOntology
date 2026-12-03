// Lean compiler output
// Module: ContinuousOntology.P4_DarkEnergyGSL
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
lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P4_gslFactor___redArg(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P4_gslFactor(lean_object*, lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P4_gslFactor___redArg(lean_object* v_inst_1_, lean_object* v_00_u03b3_2_, lean_object* v_x_3_){
_start:
{
lean_object* v_toAdd_4_; lean_object* v_toSub_5_; lean_object* v_toMul_6_; lean_object* v___x_7_; lean_object* v___x_8_; lean_object* v___x_9_; lean_object* v___x_10_; lean_object* v___x_11_; lean_object* v___x_12_; lean_object* v___x_13_; lean_object* v___x_14_; lean_object* v___x_15_; lean_object* v___x_16_; 
v_toAdd_4_ = lean_ctor_get(v_inst_1_, 0);
lean_inc(v_toAdd_4_);
v_toSub_5_ = lean_ctor_get(v_inst_1_, 1);
lean_inc_n(v_toSub_5_, 2);
v_toMul_6_ = lean_ctor_get(v_inst_1_, 2);
lean_inc_n(v_toMul_6_, 3);
v___x_7_ = lean_unsigned_to_nat(1u);
lean_inc_ref(v_inst_1_);
v___x_8_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_1_, v___x_7_);
lean_inc_n(v_x_3_, 2);
lean_inc(v___x_8_);
v___x_9_ = lean_apply_2(v_toSub_5_, v___x_8_, v_x_3_);
v___x_10_ = lean_unsigned_to_nat(2u);
v___x_11_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_1_, v___x_10_);
v___x_12_ = lean_apply_2(v_toMul_6_, v___x_11_, v_x_3_);
v___x_13_ = lean_apply_2(v_toSub_5_, v___x_8_, v___x_12_);
v___x_14_ = lean_apply_2(v_toMul_6_, v___x_9_, v___x_13_);
v___x_15_ = lean_apply_2(v_toMul_6_, v_00_u03b3_2_, v___x_14_);
v___x_16_ = lean_apply_2(v_toAdd_4_, v_x_3_, v___x_15_);
return v___x_16_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P4_gslFactor(lean_object* v_F_17_, lean_object* v_inst_18_, lean_object* v_00_u03b3_19_, lean_object* v_x_20_){
_start:
{
lean_object* v___x_21_; 
v___x_21_ = lp_ContinuousOntology_ContinuousOntology_P4_gslFactor___redArg(v_inst_18_, v_00_u03b3_19_, v_x_20_);
return v___x_21_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_OrderedField(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_P4__DarkEnergyGSL(uint8_t builtin) {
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
