// Lean compiler output
// Module: ContinuousOntology.Axioms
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
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp___redArg___lam__0(lean_object*, lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp___redArg(lean_object*, lean_object*);
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp(lean_object*, lean_object*, lean_object*, lean_object*, lean_object*);
static const lean_ctor_object lp_ContinuousOntology_ContinuousOntology_lorentzSO31___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = sizeof(lean_ctor_object) + sizeof(void*)*3 + 0, .m_other = 3, .m_tag = 0}, .m_objs = {((lean_object*)(((size_t)(6) << 1) | 1)),((lean_object*)(((size_t)(3) << 1) | 1)),((lean_object*)(((size_t)(1) << 1) | 1))}};
static const lean_object* lp_ContinuousOntology_ContinuousOntology_lorentzSO31___closed__0 = (const lean_object*)&lp_ContinuousOntology_ContinuousOntology_lorentzSO31___closed__0_value;
LEAN_EXPORT const lean_object* lp_ContinuousOntology_ContinuousOntology_lorentzSO31 = (const lean_object*)&lp_ContinuousOntology_ContinuousOntology_lorentzSO31___closed__0_value;
static const lean_ctor_object lp_ContinuousOntology_ContinuousOntology_standardModelGSM___closed__0_value = {.m_header = {.m_rc = 0, .m_cs_sz = sizeof(lean_ctor_object) + sizeof(void*)*3 + 0, .m_other = 3, .m_tag = 0}, .m_objs = {((lean_object*)(((size_t)(12) << 1) | 1)),((lean_object*)(((size_t)(12) << 1) | 1)),((lean_object*)(((size_t)(4) << 1) | 1))}};
static const lean_object* lp_ContinuousOntology_ContinuousOntology_standardModelGSM___closed__0 = (const lean_object*)&lp_ContinuousOntology_ContinuousOntology_standardModelGSM___closed__0_value;
LEAN_EXPORT const lean_object* lp_ContinuousOntology_ContinuousOntology_standardModelGSM = (const lean_object*)&lp_ContinuousOntology_ContinuousOntology_standardModelGSM___closed__0_value;
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp___redArg___lam__0(lean_object* v_g_u2081_1_, lean_object* v_g_u2082_2_, lean_object* v_x_3_){
_start:
{
lean_object* v___x_4_; lean_object* v___x_5_; 
v___x_4_ = lean_apply_1(v_g_u2081_1_, v_x_3_);
v___x_5_ = lean_apply_1(v_g_u2082_2_, v___x_4_);
return v___x_5_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp___redArg(lean_object* v_g_u2081_6_, lean_object* v_g_u2082_7_){
_start:
{
lean_object* v___f_8_; 
v___f_8_ = lean_alloc_closure((void*)(lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp___redArg___lam__0), 3, 2);
lean_closure_set(v___f_8_, 0, v_g_u2081_6_);
lean_closure_set(v___f_8_, 1, v_g_u2082_7_);
return v___f_8_;
}
}
LEAN_EXPORT lean_object* lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp(lean_object* v_C_u2081_9_, lean_object* v_C_u2082_10_, lean_object* v_C_u2083_11_, lean_object* v_g_u2081_12_, lean_object* v_g_u2082_13_){
_start:
{
lean_object* v___f_14_; 
v___f_14_ = lean_alloc_closure((void*)(lp_ContinuousOntology_ContinuousOntology_GrowthStep_comp___redArg___lam__0), 3, 2);
lean_closure_set(v___f_14_, 0, v_g_u2081_12_);
lean_closure_set(v___f_14_, 1, v_g_u2082_13_);
return v___f_14_;
}
}
lean_object* initialize_Init(uint8_t builtin);
lean_object* initialize_Init(uint8_t builtin);
void lean_initialize_runtime_module();
static bool _G_initialized = false;
LEAN_EXPORT lean_object* initialize_ContinuousOntology_ContinuousOntology_Axioms(uint8_t builtin) {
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
