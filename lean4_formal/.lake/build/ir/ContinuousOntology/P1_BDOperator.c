// Lean compiler output
// Module: ContinuousOntology.P1_BDOperator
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
lean_object* lean_nat_to_int(lean_object*);
lean_object* lean_int_neg(lean_object*);
lean_object* lean_int_mul(lean_object*, lean_object*);
lean_object* lean_int_add(lean_object*, lean_object*);
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__1;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__2_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__2;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__4_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__5_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__5;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__6_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__6;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__7_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__7;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__8_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__8;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__9_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__9;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wBD4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__1;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__2_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__2;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__3_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__3;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__4_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__5_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__5;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__6_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__6;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__7_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__7;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__8_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__8;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__9_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__9;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_wASS5;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__1;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__2_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__2;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__3_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__3;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__4_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__5_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__5;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__6_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__6;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__7_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__7;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__8_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__8;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSHalf;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__1;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__2_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__2;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__3_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__3;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__4_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__5_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__5;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSOne;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__1;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__2_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__2;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__3_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__3;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__4_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__5_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__5;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__6_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__6;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__7_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__7;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__8_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__8;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momS3Half;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__0;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__1_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__1;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__2_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__2;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__3_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__3;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__4_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__4;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__5_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__5;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__6_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__6;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__7_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__7;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_momSTwo;
static lean_once_cell_t lp_ContinuousOntology_ContinuousOntology_P1_dotInt___closed__0_once = LEAN_ONCE_CELL_INITIALIZER;
static lean_object* lp_ContinuousOntology_ContinuousOntology_P1_dotInt___closed__0;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_dotInt(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_dotInt___boxed(lean_object*, lean_object*);
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0(void){
_start:
{
lean_object* v___x_1_; lean_object* v___x_2_; 
v___x_1_ = lean_unsigned_to_nat(4u);
v___x_2_ = lean_nat_to_int(v___x_1_);
return v___x_2_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__1(void){
_start:
{
lean_object* v___x_3_; lean_object* v___x_4_; 
v___x_3_ = lean_unsigned_to_nat(36u);
v___x_4_ = lean_nat_to_int(v___x_3_);
return v___x_4_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__2(void){
_start:
{
lean_object* v___x_5_; lean_object* v___x_6_; 
v___x_5_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__1, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__1);
v___x_6_ = lean_int_neg(v___x_5_);
return v___x_6_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3(void){
_start:
{
lean_object* v___x_7_; lean_object* v___x_8_; 
v___x_7_ = lean_unsigned_to_nat(64u);
v___x_8_ = lean_nat_to_int(v___x_7_);
return v___x_8_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__4(void){
_start:
{
lean_object* v___x_9_; lean_object* v___x_10_; 
v___x_9_ = lean_unsigned_to_nat(32u);
v___x_10_ = lean_nat_to_int(v___x_9_);
return v___x_10_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__5(void){
_start:
{
lean_object* v___x_11_; lean_object* v___x_12_; 
v___x_11_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__4, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__4_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__4);
v___x_12_ = lean_int_neg(v___x_11_);
return v___x_12_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__6(void){
_start:
{
lean_object* v___x_13_; lean_object* v___x_14_; lean_object* v___x_15_; 
v___x_13_ = lean_box(0);
v___x_14_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__5, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__5_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__5);
v___x_15_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_15_, 0, v___x_14_);
lean_ctor_set(v___x_15_, 1, v___x_13_);
return v___x_15_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__7(void){
_start:
{
lean_object* v___x_16_; lean_object* v___x_17_; lean_object* v___x_18_; 
v___x_16_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__6, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__6_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__6);
v___x_17_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3);
v___x_18_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_18_, 0, v___x_17_);
lean_ctor_set(v___x_18_, 1, v___x_16_);
return v___x_18_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__8(void){
_start:
{
lean_object* v___x_19_; lean_object* v___x_20_; lean_object* v___x_21_; 
v___x_19_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__7, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__7_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__7);
v___x_20_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__2, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__2_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__2);
v___x_21_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_21_, 0, v___x_20_);
lean_ctor_set(v___x_21_, 1, v___x_19_);
return v___x_21_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__9(void){
_start:
{
lean_object* v___x_22_; lean_object* v___x_23_; lean_object* v___x_24_; 
v___x_22_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__8, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__8_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__8);
v___x_23_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0);
v___x_24_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_24_, 0, v___x_23_);
lean_ctor_set(v___x_24_, 1, v___x_22_);
return v___x_24_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4(void){
_start:
{
lean_object* v___x_25_; 
v___x_25_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__9, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__9_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__9);
return v___x_25_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__0(void){
_start:
{
lean_object* v___x_26_; lean_object* v___x_27_; 
v___x_26_ = lean_unsigned_to_nat(56u);
v___x_27_ = lean_nat_to_int(v___x_26_);
return v___x_27_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__1(void){
_start:
{
lean_object* v___x_28_; lean_object* v___x_29_; 
v___x_28_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__0);
v___x_29_ = lean_int_neg(v___x_28_);
return v___x_29_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__2(void){
_start:
{
lean_object* v___x_30_; lean_object* v___x_31_; 
v___x_30_ = lean_unsigned_to_nat(164u);
v___x_31_ = lean_nat_to_int(v___x_30_);
return v___x_31_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__3(void){
_start:
{
lean_object* v___x_32_; lean_object* v___x_33_; 
v___x_32_ = lean_unsigned_to_nat(176u);
v___x_33_ = lean_nat_to_int(v___x_32_);
return v___x_33_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__4(void){
_start:
{
lean_object* v___x_34_; lean_object* v___x_35_; 
v___x_34_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__3);
v___x_35_ = lean_int_neg(v___x_34_);
return v___x_35_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__5(void){
_start:
{
lean_object* v___x_36_; lean_object* v___x_37_; lean_object* v___x_38_; 
v___x_36_ = lean_box(0);
v___x_37_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3);
v___x_38_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_38_, 0, v___x_37_);
lean_ctor_set(v___x_38_, 1, v___x_36_);
return v___x_38_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__6(void){
_start:
{
lean_object* v___x_39_; lean_object* v___x_40_; lean_object* v___x_41_; 
v___x_39_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__5, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__5_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__5);
v___x_40_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__4, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__4_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__4);
v___x_41_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_41_, 0, v___x_40_);
lean_ctor_set(v___x_41_, 1, v___x_39_);
return v___x_41_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__7(void){
_start:
{
lean_object* v___x_42_; lean_object* v___x_43_; lean_object* v___x_44_; 
v___x_42_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__6, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__6_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__6);
v___x_43_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__2, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__2_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__2);
v___x_44_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_44_, 0, v___x_43_);
lean_ctor_set(v___x_44_, 1, v___x_42_);
return v___x_44_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__8(void){
_start:
{
lean_object* v___x_45_; lean_object* v___x_46_; lean_object* v___x_47_; 
v___x_45_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__7, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__7_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__7);
v___x_46_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__1, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__1);
v___x_47_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_47_, 0, v___x_46_);
lean_ctor_set(v___x_47_, 1, v___x_45_);
return v___x_47_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__9(void){
_start:
{
lean_object* v___x_48_; lean_object* v___x_49_; lean_object* v___x_50_; 
v___x_48_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__8, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__8_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__8);
v___x_49_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0);
v___x_50_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_50_, 0, v___x_49_);
lean_ctor_set(v___x_50_, 1, v___x_48_);
return v___x_50_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5(void){
_start:
{
lean_object* v___x_51_; 
v___x_51_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__9, &lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__9_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5___closed__9);
return v___x_51_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0(void){
_start:
{
lean_object* v___x_52_; lean_object* v___x_53_; 
v___x_52_ = lean_unsigned_to_nat(128u);
v___x_53_ = lean_nat_to_int(v___x_52_);
return v___x_53_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__1(void){
_start:
{
lean_object* v___x_54_; lean_object* v___x_55_; 
v___x_54_ = lean_unsigned_to_nat(48u);
v___x_55_ = lean_nat_to_int(v___x_54_);
return v___x_55_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__2(void){
_start:
{
lean_object* v___x_56_; lean_object* v___x_57_; 
v___x_56_ = lean_unsigned_to_nat(40u);
v___x_57_ = lean_nat_to_int(v___x_56_);
return v___x_57_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__3(void){
_start:
{
lean_object* v___x_58_; lean_object* v___x_59_; 
v___x_58_ = lean_unsigned_to_nat(35u);
v___x_59_ = lean_nat_to_int(v___x_58_);
return v___x_59_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__4(void){
_start:
{
lean_object* v___x_60_; lean_object* v___x_61_; lean_object* v___x_62_; 
v___x_60_ = lean_box(0);
v___x_61_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__3);
v___x_62_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_62_, 0, v___x_61_);
lean_ctor_set(v___x_62_, 1, v___x_60_);
return v___x_62_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__5(void){
_start:
{
lean_object* v___x_63_; lean_object* v___x_64_; lean_object* v___x_65_; 
v___x_63_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__4, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__4_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__4);
v___x_64_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__2, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__2_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__2);
v___x_65_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_65_, 0, v___x_64_);
lean_ctor_set(v___x_65_, 1, v___x_63_);
return v___x_65_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__6(void){
_start:
{
lean_object* v___x_66_; lean_object* v___x_67_; lean_object* v___x_68_; 
v___x_66_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__5, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__5_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__5);
v___x_67_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__1, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__1);
v___x_68_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_68_, 0, v___x_67_);
lean_ctor_set(v___x_68_, 1, v___x_66_);
return v___x_68_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__7(void){
_start:
{
lean_object* v___x_69_; lean_object* v___x_70_; lean_object* v___x_71_; 
v___x_69_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__6, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__6_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__6);
v___x_70_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__3);
v___x_71_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_71_, 0, v___x_70_);
lean_ctor_set(v___x_71_, 1, v___x_69_);
return v___x_71_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__8(void){
_start:
{
lean_object* v___x_72_; lean_object* v___x_73_; lean_object* v___x_74_; 
v___x_72_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__7, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__7_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__7);
v___x_73_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0);
v___x_74_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_74_, 0, v___x_73_);
lean_ctor_set(v___x_74_, 1, v___x_72_);
return v___x_74_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf(void){
_start:
{
lean_object* v___x_75_; 
v___x_75_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__8, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__8_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__8);
return v___x_75_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0(void){
_start:
{
lean_object* v___x_76_; lean_object* v___x_77_; 
v___x_76_ = lean_unsigned_to_nat(1u);
v___x_77_ = lean_nat_to_int(v___x_76_);
return v___x_77_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__1(void){
_start:
{
lean_object* v___x_78_; lean_object* v___x_79_; lean_object* v___x_80_; 
v___x_78_ = lean_box(0);
v___x_79_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0);
v___x_80_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_80_, 0, v___x_79_);
lean_ctor_set(v___x_80_, 1, v___x_78_);
return v___x_80_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__2(void){
_start:
{
lean_object* v___x_81_; lean_object* v___x_82_; lean_object* v___x_83_; 
v___x_81_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__1, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__1);
v___x_82_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0);
v___x_83_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_83_, 0, v___x_82_);
lean_ctor_set(v___x_83_, 1, v___x_81_);
return v___x_83_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__3(void){
_start:
{
lean_object* v___x_84_; lean_object* v___x_85_; lean_object* v___x_86_; 
v___x_84_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__2, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__2_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__2);
v___x_85_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0);
v___x_86_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_86_, 0, v___x_85_);
lean_ctor_set(v___x_86_, 1, v___x_84_);
return v___x_86_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__4(void){
_start:
{
lean_object* v___x_87_; lean_object* v___x_88_; lean_object* v___x_89_; 
v___x_87_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__3);
v___x_88_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0);
v___x_89_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_89_, 0, v___x_88_);
lean_ctor_set(v___x_89_, 1, v___x_87_);
return v___x_89_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__5(void){
_start:
{
lean_object* v___x_90_; lean_object* v___x_91_; lean_object* v___x_92_; 
v___x_90_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__4, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__4_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__4);
v___x_91_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0);
v___x_92_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_92_, 0, v___x_91_);
lean_ctor_set(v___x_92_, 1, v___x_90_);
return v___x_92_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne(void){
_start:
{
lean_object* v___x_93_; 
v___x_93_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__5, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__5_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__5);
return v___x_93_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__0(void){
_start:
{
lean_object* v___x_94_; lean_object* v___x_95_; 
v___x_94_ = lean_unsigned_to_nat(192u);
v___x_95_ = lean_nat_to_int(v___x_94_);
return v___x_95_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__1(void){
_start:
{
lean_object* v___x_96_; lean_object* v___x_97_; 
v___x_96_ = lean_unsigned_to_nat(240u);
v___x_97_ = lean_nat_to_int(v___x_96_);
return v___x_97_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__2(void){
_start:
{
lean_object* v___x_98_; lean_object* v___x_99_; 
v___x_98_ = lean_unsigned_to_nat(280u);
v___x_99_ = lean_nat_to_int(v___x_98_);
return v___x_99_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__3(void){
_start:
{
lean_object* v___x_100_; lean_object* v___x_101_; 
v___x_100_ = lean_unsigned_to_nat(315u);
v___x_101_ = lean_nat_to_int(v___x_100_);
return v___x_101_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__4(void){
_start:
{
lean_object* v___x_102_; lean_object* v___x_103_; lean_object* v___x_104_; 
v___x_102_ = lean_box(0);
v___x_103_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__3);
v___x_104_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_104_, 0, v___x_103_);
lean_ctor_set(v___x_104_, 1, v___x_102_);
return v___x_104_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__5(void){
_start:
{
lean_object* v___x_105_; lean_object* v___x_106_; lean_object* v___x_107_; 
v___x_105_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__4, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__4_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__4);
v___x_106_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__2, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__2_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__2);
v___x_107_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_107_, 0, v___x_106_);
lean_ctor_set(v___x_107_, 1, v___x_105_);
return v___x_107_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__6(void){
_start:
{
lean_object* v___x_108_; lean_object* v___x_109_; lean_object* v___x_110_; 
v___x_108_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__5, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__5_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__5);
v___x_109_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__1, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__1);
v___x_110_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_110_, 0, v___x_109_);
lean_ctor_set(v___x_110_, 1, v___x_108_);
return v___x_110_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__7(void){
_start:
{
lean_object* v___x_111_; lean_object* v___x_112_; lean_object* v___x_113_; 
v___x_111_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__6, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__6_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__6);
v___x_112_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__0);
v___x_113_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_113_, 0, v___x_112_);
lean_ctor_set(v___x_113_, 1, v___x_111_);
return v___x_113_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__8(void){
_start:
{
lean_object* v___x_114_; lean_object* v___x_115_; lean_object* v___x_116_; 
v___x_114_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__7, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__7_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__7);
v___x_115_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf___closed__0);
v___x_116_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_116_, 0, v___x_115_);
lean_ctor_set(v___x_116_, 1, v___x_114_);
return v___x_116_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half(void){
_start:
{
lean_object* v___x_117_; 
v___x_117_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__8, &lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__8_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half___closed__8);
return v___x_117_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__0(void){
_start:
{
lean_object* v___x_118_; lean_object* v___x_119_; 
v___x_118_ = lean_unsigned_to_nat(2u);
v___x_119_ = lean_nat_to_int(v___x_118_);
return v___x_119_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__1(void){
_start:
{
lean_object* v___x_120_; lean_object* v___x_121_; 
v___x_120_ = lean_unsigned_to_nat(3u);
v___x_121_ = lean_nat_to_int(v___x_120_);
return v___x_121_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__2(void){
_start:
{
lean_object* v___x_122_; lean_object* v___x_123_; 
v___x_122_ = lean_unsigned_to_nat(5u);
v___x_123_ = lean_nat_to_int(v___x_122_);
return v___x_123_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__3(void){
_start:
{
lean_object* v___x_124_; lean_object* v___x_125_; lean_object* v___x_126_; 
v___x_124_ = lean_box(0);
v___x_125_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__2, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__2_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__2);
v___x_126_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_126_, 0, v___x_125_);
lean_ctor_set(v___x_126_, 1, v___x_124_);
return v___x_126_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__4(void){
_start:
{
lean_object* v___x_127_; lean_object* v___x_128_; lean_object* v___x_129_; 
v___x_127_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__3, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__3_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__3);
v___x_128_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4___closed__0);
v___x_129_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_129_, 0, v___x_128_);
lean_ctor_set(v___x_129_, 1, v___x_127_);
return v___x_129_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__5(void){
_start:
{
lean_object* v___x_130_; lean_object* v___x_131_; lean_object* v___x_132_; 
v___x_130_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__4, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__4_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__4);
v___x_131_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__1, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__1_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__1);
v___x_132_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_132_, 0, v___x_131_);
lean_ctor_set(v___x_132_, 1, v___x_130_);
return v___x_132_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__6(void){
_start:
{
lean_object* v___x_133_; lean_object* v___x_134_; lean_object* v___x_135_; 
v___x_133_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__5, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__5_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__5);
v___x_134_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__0);
v___x_135_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_135_, 0, v___x_134_);
lean_ctor_set(v___x_135_, 1, v___x_133_);
return v___x_135_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__7(void){
_start:
{
lean_object* v___x_136_; lean_object* v___x_137_; lean_object* v___x_138_; 
v___x_136_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__6, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__6_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__6);
v___x_137_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne___closed__0);
v___x_138_ = lean_alloc_ctor(1, 2, 0);
lean_ctor_set(v___x_138_, 0, v___x_137_);
lean_ctor_set(v___x_138_, 1, v___x_136_);
return v___x_138_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo(void){
_start:
{
lean_object* v___x_139_; 
v___x_139_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__7, &lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__7_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo___closed__7);
return v___x_139_;
}
}
static lean_object* _init_lp_ContinuousOntology_ContinuousOntology_P1_dotInt___closed__0(void){
_start:
{
lean_object* v___x_140_; lean_object* v___x_141_; 
v___x_140_ = lean_unsigned_to_nat(0u);
v___x_141_ = lean_nat_to_int(v___x_140_);
return v___x_141_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_dotInt(lean_object* v_x_142_, lean_object* v_x_143_){
_start:
{
if (lean_obj_tag(v_x_142_) == 0)
{
goto v___jp_144_;
}
else
{
if (lean_obj_tag(v_x_143_) == 0)
{
goto v___jp_144_;
}
else
{
lean_object* v_head_146_; lean_object* v_tail_147_; lean_object* v_head_148_; lean_object* v_tail_149_; lean_object* v___x_150_; lean_object* v___x_151_; lean_object* v___x_152_; 
v_head_146_ = lean_ctor_get(v_x_142_, 0);
v_tail_147_ = lean_ctor_get(v_x_142_, 1);
v_head_148_ = lean_ctor_get(v_x_143_, 0);
v_tail_149_ = lean_ctor_get(v_x_143_, 1);
v___x_150_ = lean_int_mul(v_head_146_, v_head_148_);
v___x_151_ = lp_ContinuousOntology_ContinuousOntology_P1_dotInt(v_tail_147_, v_tail_149_);
v___x_152_ = lean_int_add(v___x_150_, v___x_151_);
lean_dec(v___x_151_);
lean_dec(v___x_150_);
return v___x_152_;
}
}
v___jp_144_:
{
lean_object* v___x_145_; 
v___x_145_ = lean_obj_once(&lp_ContinuousOntology_ContinuousOntology_P1_dotInt___closed__0, &lp_ContinuousOntology_ContinuousOntology_P1_dotInt___closed__0_once, _init_lp_ContinuousOntology_ContinuousOntology_P1_dotInt___closed__0);
return v___x_145_;
}
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_P1_dotInt___boxed(lean_object* v_x_153_, lean_object* v_x_154_){
_start:
{
lean_object* v_res_155_; 
v_res_155_ = lp_ContinuousOntology_ContinuousOntology_P1_dotInt(v_x_153_, v_x_154_);
lean_dec(v_x_154_);
lean_dec(v_x_153_);
return v_res_155_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_ContinuousOntology_ContinuousOntology_OrderedField(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_P1__BDOperator(uint8_t builtin) {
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
lp_ContinuousOntology_ContinuousOntology_P1_wBD4 = _init_lp_ContinuousOntology_ContinuousOntology_P1_wBD4();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P1_wBD4);
lp_ContinuousOntology_ContinuousOntology_P1_wASS5 = _init_lp_ContinuousOntology_ContinuousOntology_P1_wASS5();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P1_wASS5);
lp_ContinuousOntology_ContinuousOntology_P1_momSHalf = _init_lp_ContinuousOntology_ContinuousOntology_P1_momSHalf();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P1_momSHalf);
lp_ContinuousOntology_ContinuousOntology_P1_momSOne = _init_lp_ContinuousOntology_ContinuousOntology_P1_momSOne();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P1_momSOne);
lp_ContinuousOntology_ContinuousOntology_P1_momS3Half = _init_lp_ContinuousOntology_ContinuousOntology_P1_momS3Half();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P1_momS3Half);
lp_ContinuousOntology_ContinuousOntology_P1_momSTwo = _init_lp_ContinuousOntology_ContinuousOntology_P1_momSTwo();
lean_mark_persistent(lp_ContinuousOntology_ContinuousOntology_P1_momSTwo);
return lean_io_result_mk_ok(lean_box(0));
}
#ifdef __cplusplus
}
#endif
