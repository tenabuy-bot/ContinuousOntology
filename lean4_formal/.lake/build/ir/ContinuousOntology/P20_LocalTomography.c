// Lean compiler output
// Module: ContinuousOntology.P20_LocalTomography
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
lean_object* lean_nat_to_int(lean_object*);
lean_object* lean_int_mul(lean_object*, lean_object*);
lean_object* lean_int_sub(lean_object*, lean_object*);
lean_object* lean_int_add(lean_object*, lean_object*);
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__1;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_K2(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_K2___boxed(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_tomographyDefect4(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_tomographyDefect4___boxed(lean_object*, lean_object*, lean_object*);
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0(void){
_start:
{
lean_object* v___x_1_; lean_object* v___x_2_; 
v___x_1_ = lean_unsigned_to_nat(2u);
v___x_2_ = lean_nat_to_int(v___x_1_);
return v___x_2_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__1(void){
_start:
{
lean_object* v___x_3_; lean_object* v___x_4_; 
v___x_3_ = lean_unsigned_to_nat(1u);
v___x_4_ = lean_nat_to_int(v___x_3_);
return v___x_4_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_K2(lean_object* v_00_u03b2_5_, lean_object* v_n_6_){
_start:
{
lean_object* v___x_7_; lean_object* v___x_8_; lean_object* v___x_9_; lean_object* v___x_10_; lean_object* v___x_11_; lean_object* v___x_12_; lean_object* v___x_13_; 
v___x_7_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0, &lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0);
v___x_8_ = lean_int_mul(v___x_7_, v_n_6_);
v___x_9_ = lean_int_mul(v_00_u03b2_5_, v_n_6_);
v___x_10_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__1, &lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__1);
v___x_11_ = lean_int_sub(v_n_6_, v___x_10_);
v___x_12_ = lean_int_mul(v___x_9_, v___x_11_);
lean_dec(v___x_11_);
lean_dec(v___x_9_);
v___x_13_ = lean_int_add(v___x_8_, v___x_12_);
lean_dec(v___x_12_);
lean_dec(v___x_8_);
return v___x_13_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_K2___boxed(lean_object* v_00_u03b2_14_, lean_object* v_n_15_){
_start:
{
lean_object* v_res_16_; 
v_res_16_ = lp_ContinuousOntology_ContinuousOntology_P20_K2(v_00_u03b2_14_, v_n_15_);
lean_dec(v_n_15_);
lean_dec(v_00_u03b2_14_);
return v_res_16_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_tomographyDefect4(lean_object* v_00_u03b2_17_, lean_object* v_nA_18_, lean_object* v_nB_19_){
_start:
{
lean_object* v___x_20_; lean_object* v___x_21_; lean_object* v___x_22_; lean_object* v___x_23_; lean_object* v___x_24_; lean_object* v___x_25_; lean_object* v___x_26_; lean_object* v___x_27_; 
v___x_20_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0, &lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P20_K2___closed__0);
v___x_21_ = lean_int_mul(v_nA_18_, v_nB_19_);
v___x_22_ = lp_ContinuousOntology_ContinuousOntology_P20_K2(v_00_u03b2_17_, v___x_21_);
lean_dec(v___x_21_);
v___x_23_ = lean_int_mul(v___x_20_, v___x_22_);
lean_dec(v___x_22_);
v___x_24_ = lp_ContinuousOntology_ContinuousOntology_P20_K2(v_00_u03b2_17_, v_nA_18_);
v___x_25_ = lp_ContinuousOntology_ContinuousOntology_P20_K2(v_00_u03b2_17_, v_nB_19_);
v___x_26_ = lean_int_mul(v___x_24_, v___x_25_);
lean_dec(v___x_25_);
lean_dec(v___x_24_);
v___x_27_ = lean_int_sub(v___x_23_, v___x_26_);
lean_dec(v___x_26_);
lean_dec(v___x_23_);
return v___x_27_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P20_tomographyDefect4___boxed(lean_object* v_00_u03b2_28_, lean_object* v_nA_29_, lean_object* v_nB_30_){
_start:
{
lean_object* v_res_31_; 
v_res_31_ = lp_ContinuousOntology_ContinuousOntology_P20_tomographyDefect4(v_00_u03b2_28_, v_nA_29_, v_nB_30_);
lean_dec(v_nB_30_);
lean_dec(v_nA_29_);
lean_dec(v_00_u03b2_28_);
return v_res_31_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_P20__LocalTomography(uint8_t builtin) {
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
