// Lean compiler output
// Module: ContinuousOntology.OrderedField
// Imports: public import Init public meta import Init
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
uint8_t lean_nat_dec_eq(lean_object*, lean_object*);
lean_object* lean_nat_sub(lean_object*, lean_object*);
lean_object* lean_nat_add(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg___boxed(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___boxed(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___redArg___boxed(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___boxed(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(lean_object* v_inst_1_, lean_object* v_x_2_){
_start:
{
lean_object* v_toAdd_3_; lean_object* v_zero_4_; lean_object* v_one_5_; lean_object* v_zero_6_; uint8_t v_isZero_7_; 
v_toAdd_3_ = lean_ctor_get(v_inst_1_, 0);
lean_inc(v_toAdd_3_);
v_zero_4_ = lean_ctor_get(v_inst_1_, 7);
v_one_5_ = lean_ctor_get(v_inst_1_, 8);
lean_inc(v_one_5_);
v_zero_6_ = lean_unsigned_to_nat(0u);
v_isZero_7_ = lean_nat_dec_eq(v_x_2_, v_zero_6_);
if (v_isZero_7_ == 1)
{
lean_inc(v_zero_4_);
lean_dec(v_one_5_);
lean_dec(v_toAdd_3_);
lean_dec_ref(v_inst_1_);
return v_zero_4_;
}
else
{
lean_object* v_one_8_; lean_object* v_n_9_; uint8_t v_isZero_10_; 
v_one_8_ = lean_unsigned_to_nat(1u);
v_n_9_ = lean_nat_sub(v_x_2_, v_one_8_);
v_isZero_10_ = lean_nat_dec_eq(v_n_9_, v_zero_6_);
if (v_isZero_10_ == 1)
{
lean_dec(v_n_9_);
lean_dec(v_toAdd_3_);
lean_dec_ref(v_inst_1_);
return v_one_5_;
}
else
{
lean_object* v_n_11_; lean_object* v___x_12_; lean_object* v___x_13_; lean_object* v___x_14_; 
v_n_11_ = lean_nat_sub(v_n_9_, v_one_8_);
lean_dec(v_n_9_);
v___x_12_ = lean_nat_add(v_n_11_, v_one_8_);
lean_dec(v_n_11_);
v___x_13_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_1_, v___x_12_);
lean_dec(v___x_12_);
v___x_14_ = lean_apply_2(v_toAdd_3_, v___x_13_, v_one_5_);
return v___x_14_;
}
}
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg___boxed(lean_object* v_inst_15_, lean_object* v_x_16_){
_start:
{
lean_object* v_res_17_; 
v_res_17_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_15_, v_x_16_);
lean_dec(v_x_16_);
return v_res_17_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux(lean_object* v_F_18_, lean_object* v_inst_19_, lean_object* v_x_20_){
_start:
{
lean_object* v___x_21_; 
v___x_21_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_19_, v_x_20_);
return v___x_21_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___boxed(lean_object* v_F_22_, lean_object* v_inst_23_, lean_object* v_x_24_){
_start:
{
lean_object* v_res_25_; 
v_res_25_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux(v_F_22_, v_inst_23_, v_x_24_);
lean_dec(v_x_24_);
return v_res_25_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___redArg(lean_object* v_inst_26_, lean_object* v_n_27_){
_start:
{
lean_object* v___x_28_; 
v___x_28_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_26_, v_n_27_);
return v___x_28_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___redArg___boxed(lean_object* v_inst_29_, lean_object* v_n_30_){
_start:
{
lean_object* v_res_31_; 
v_res_31_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___redArg(v_inst_29_, v_n_30_);
lean_dec(v_n_30_);
return v_res_31_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat(lean_object* v_F_32_, lean_object* v_inst_33_, lean_object* v_n_34_){
_start:
{
lean_object* v___x_35_; 
v___x_35_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_ofNatAux___redArg(v_inst_33_, v_n_34_);
return v___x_35_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat___boxed(lean_object* v_F_36_, lean_object* v_inst_37_, lean_object* v_n_38_){
_start:
{
lean_object* v_res_39_; 
v_res_39_ = lp_ContinuousOntology_ContinuousOntology_LinearOrderedField_instOfNat(v_F_36_, v_inst_37_, v_n_38_);
lean_dec(v_n_38_);
return v_res_39_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_OrderedField(uint8_t builtin) {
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
return lean_io_result_mk_ok(lean_box(0));
}
#ifdef __cplusplus
}
#endif
