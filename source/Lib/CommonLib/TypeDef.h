/* The copyright in this software is being made available under the BSD
 * License, included below. This software may be subject to other third party
 * and contributor rights, including patent rights, and no such rights are
 * granted under this license.
 *
 * Copyright (c) 2010-2024, ITU/ISO/IEC
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 *  * Redistributions of source code must retain the above copyright notice,
 *    this list of conditions and the following disclaimer.
 *  * Redistributions in binary form must reproduce the above copyright notice,
 *    this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *  * Neither the name of the ITU/ISO/IEC nor the names of its contributors may
 *    be used to endorse or promote products derived from this software without
 *    specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS
 * BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
 * CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
 * SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
 * INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
 * ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF
 * THE POSSIBILITY OF SUCH DAMAGE.
 */

/** \file     TypeDef.h
    \brief    Define macros, basic types, new types and enumerations
*/

#ifndef __TYPEDEF__
#define __TYPEDEF__

#ifndef __COMMONDEF__
#error Include CommonDef.h not TypeDef.h
#endif

#include <array>
#include <vector>
#include <utility>
#include <sstream>
#include <cstddef>
#include <cstring>
#include <assert.h>
#include <cassert>
#include "CommonDef.h"


#define BASE_STRUCTURE                                    1 // VTM extension to large blocks
#define TOOLS                                             1 // ECM tools
#define TOOLS_EXTENSIONS                                  1 // ECM tools extensions

#define LOSSLESS_SPEEDUP                                  1

#define LOSSY_INTRA_SPEEDUP                               1
#define LOSSY_INTER_SPEEDUP                               1
#define LOSSY_TRANSFORM_COEFFICIENTS_SPEEDUP              1


#if BASE_STRUCTURE
// Encoder optimization
#define INTRA_CHROMA_ENCODER_OPT                          1 // SATD cost structure and prediction buffer for intra chroma modes. Must be enabled to speed up encoder in intra chroma
#define JVET_AF0177_ALF_COV_FLOAT                         1 // JVET-AF0177: Use float for ALF and CCALF covariance matrix
#define CACHE_INTRA_PREDICTIONS                           1 // Cache intra predictions and reuse across MTS loop
#define JVET_X0144_MAX_MTT_DEPTH_TID                      1 // JVET-X0144: max MTT hierarchy depth set by temporal ID
#if JVET_X0144_MAX_MTT_DEPTH_TID
#define JVET_AA0098_MTT_DEPTH_TID_BY_QP                   1 // JVET-AA0098: MTT depth based on QP
#endif
#define JVET_AJ0226_MTT_SKIP                              1 // JVET-AJ0226: MTT early termination applied to 64x64 & 32x32 luma CUs  


// Normative
#define CTU_256                                           1 // Add CTU 256
#if CTU_256
#define TU_256                                            1 // Add TU 256, removed MTS zero out
#endif
#if TU_256
#define LMCS_CHROMA_CALC_CU                               1 // Derive chroma LMCS parameter based on neighbor CUs. Needed by VPDU removal and 128x128 transform.
#endif
#define AFFINE_RM_CONSTRAIN                               1 // Remove affine MC bandwidth constrain, and remove affine inheritance CTU boundary constrain

//-- Intra
#define INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS             1 // Enable 2xN and Nx2 block by removing SCIPU constraints
#define CCLM_LATENCY_RESTRICTION_RMV                      1 // remove the latency between luma and chroma restriction of CCLM
#define LMS_LINEAR_MODEL                                  1 // LMS for parameters derivation of CCLM and MMLM mode, Remove constraint in derivation of neighbouring samples
#define CONVO_CROSS_COMP_MODEL                            1 // General functions for convolutional cross-component model (CCCM) from JVET_AA0057_CCCM, JVET_AB0174_CCCM_DIV_FREE, JVET_AC0053_GAUSSIAN_SOLVER

//-- Inter
#define CIIP_RM_BLOCK_SIZE_CONSTRAINTS                    1 // Remove the 64x64 restriction and enable 8x4/4x8 block for CIIP
#define CONVERT_NUM_TU_SPLITS_TO_CFG                      1 // Convert number of TU splits to config parameter to lower memory
#define INTRA_MTS_MAX_SIZE_CFG                            1 // Part of AHG7_MTS_TOOLOFF_CFG in ECM-16.1, use an SPS flag to control max intra MTS size
#define INTER_RM_SIZE_CONSTRAINTS                         1 // Remove inter size constraints
#define JVET_AH0068_RM_TEMP_BUFF_CONSTRAINT               1 // JVET-AH0068 test a: Removing the one-CTU-row temporal buffer constraint for all relevant tools

//-- Transform
#define DERIVE_VIPM                                       1 // Function for VIPM Assignment for non-regular Intra Modes. Returns PLANAR_IDX as default.
#define INTRA_TRANS_ENC_OPT                               1 // SW optimization for transform
#endif

#if TOOLS

// NNLF interface 
#if JVET_AL0228_NNLF_INTERFACES
// legacy macro NNVC
#define NN_LF_UNIFIED                                     1 // activate the NNLF
#define NN_COMMON_SPS                                     1 // signalling only
#define JVET_AJ0066                                       1 
#define JVET_AJ0054_EARLY_CROPPING                        1

#define NNVC_JVET_AG0196_CABAC_RETRAIN                    1 // fix to enable ag0196 use in NNVC
#define JVET_AC0089_COMBINE_INTRA_INTER                   1 // use of IPB data
#define JVET_AF0043_AF0205_PADDING                        1
#define JVET_AJ0166_BlOCK_SIZE_INV                        1
#define JVET_AJ0124_QP_BLOCK                              1
#define JVET_AF0085_RESIDUAL_ADJ                          1 // JVET-AF0085: residual offset adjustment for LOP and HOP
#define JVET_AH0080_TRANS_INPUT                           1 // JVET-AH0080: joint LOP model with inputs transformed
#define JVET_AK0093_NON_NORMATIVE_TDO                     0 // JVET-AK0093: non-normative TDO

#define NN_COMMON_API                                     1
#define NNVC_DUMP_DATA                                    0
#define NNVC_USE_REC_BEFORE_DBF                           1 // reconstruction before DBF
#define NNVC_USE_PRED                                     1 // prediction
#define NNVC_USE_BS                                       1 // BS of DBF
#define NNVC_USE_QP                                       1 // QP
#define JVET_AC0089_NNVC_USE_BPM_INFO                     1 // JVET-AC0089: dump Block Prediction Mode

#define NN_LF_FIX_DIR                                     1

using TypeSadlLFUnified = int16_t;
#endif
//Partitioning
#define JVET_AH0135_TEMPORAL_PARTITIONING                 1 // JVET-AH0135: Temporal partitioning prediction
#define JVET_AI0087_BTCUS_RESTRICTION                     1 // JVET-AI0087: Restriction on BT CUs from applying QT like partitioning structure

// Intra
#define PDP                                               1 // Matrix based position dependent intra prediction replacing conventional intra modes
#define MMLM                                              1 // multi-model linear model
#define INTRA_EXT_TAP                                     1 // Extended-tap (6 & 8) intra prediction. Includes INTRA_6TAP and JVET-AK0087.
#define GRAD_PDPC                                         1 // gradient PDPC extension for angular-intra modes for luma.
#define DIMD                                              1 // Decoder side intra mode derivation
#define TIMD                                              1 // Template based intra mode derivation and fusion
#define SECONDARY_MPM                                     1 // Primary MPM and Secondary MPM: Add neighbouring modes into MPMs from positions AR, BL, AL, derived modes
#define JVET_AD0085_MPM_SORTING                           1 // JVET-AD0085: Template-based intra MPM list construction
#define JVET_Y0116_EXTENDED_MRL_LIST                      1 // Multi reference lines extension
#define JVET_AB0157_INTRA_FUSION                          1 // JVET-AB0157: Intra prediction fusion

#define SGPM                                              1
#if SGPM
#define RSGPM                                             1
#define JVET_AK0222_SGPM_DIMD_LFNST                       1 // JVET-AK0222: Improved LFNST/NSPT kernel set selection for SGPM: requires SGPM
#endif
#define JVET_Z0050_CCLM_SLOPE                             1 // CCLM slope adjustment
#define INTRA_CHROMA_CCCM                                 1 // Intra Chroma CCCM Mode: JVET_AA0057_CCCM, JVET_AB0143_CCCM_TS, JVET_AC0147_CCCM_NO_SUBSAMPLING, JVET_AD0202_CCCM_MDF
#if INTRA_CHROMA_CCCM
#define CCCM_CHROMA_FUSION                                1 // Chroma fusions part in geneChromaFusionPred under JVET_AL0191_INTRA_CHROMA_ENCOPT_CCP_CONSTRAINTS
#endif
#define JVET_AG0154_DECODER_DERIVED_CCP_FUSION            1 // JVET-AG0154: Decoder derived CCP mode with fusion candidates
#define JVET_AA0126_GLM                                   1 // JVET-AA0126: Gradient linear model, includes JVET_AB0092_GLM_WITH_LUMA
#define JVET_AD0188_CCP_MERGE                             1 // JVET-AD0188: Non-local cross-component prediction and cross-component merge mode
#if JVET_AD0188_CCP_MERGE
#define JVET_AL0126_CCP_MERGE_WITH_ADJUST                 1 // JVET-AL0126: CCP merge mode with adjustment
#endif
#define JVET_AD0120_LBCCP                                 1 // JVET-AD0120: Local-Boosting Cross-Component Prediction, wherein the template part is controlled by CCCM SPS
#define JVET_AH0136_CHROMA_REORDERING                     1 // JVET-AH0136: Non-LM intra chroma modes reordering
#define JVET_AK0118_BF_FOR_INTRA_PRED                     1 // JVET-AK0118: Bilateral Filter for Intra Prediction
#define JVET_AJ0249_NEURAL_NETWORK_BASED                  1 // JVET-AJ0249: Neural network-based intra prediction with DIMD mode derivation
#define TMRL                                              1 // Template-based Multiple Reference Line
#if JVET_AJ0249_NEURAL_NETWORK_BASED
#define JVET_AL0125_IMPROVEMENT_ON_MPM                    1 // JVET-AL0125: improvement on MPM
#endif
#define JVET_AH0065_RELAX_LINE_BUFFER                     1 // JVET-AH0065: Relaxing line buffer restriction
#define EIP                                               1 // JVET-AG0058, JVET-AH0086, JVET-AI0066, JVET-AJ0082

// IBC
#define IBC_LIST_MODIFY                                   1 // JVET-Y0058: New BV candidates and vaild check for BV candidates
#define IBC_ARMC_TM                                       1 // JVET-Y0058: Adaptive reordering of IBC merge candidates with template matching; in addition, JVET_Z0075_IBC_HMVP_ENLARGE (JVET-Z0075: Enlarged HMVP table for IBC)
#define JVET_AG0091_ARBVP                                 1 // JVET-AG0091: Auto-relocated block vector prediction
#define JVET_Z0131_IBC_BVD_BINARIZATION                   1 // JVET-Z0131: Block vector difference binarization
#define JVET_AA0070_RRIBC                                 1 // JVET-AA0070: Reconstruction-Reordered IBC
#define JVET_AC0112_IBC_CIIP                              1 // JVET-AC0112: Combined IBC and intra prediction (IBC-CIIP)
#define JVET_AC0112_IBC_GPM                               1 // JVET-AC0112: IBC with geometry partitioning mode (IBC-GPM)
#define JVET_AC0112_IBC_LIC                               1 // JVET-AC0112: IBC with local illumination compensation (IBC-LIC)
#define JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS   1 // JVET-AD0208: IBC adaptation for camera-captured contents and IBC extension to fractional-pel BV
#define JVET_Z0153_IBC_EXT_REF                            1 // JVET-Z0153: Extend reference area for IBC; in addition, JVET_AA0106_IBCBUF_CTU256 (JVET-AA0106: Adjust IBC reference area to 2*128 rows above the current CTU)
#if JVET_Z0153_IBC_EXT_REF
#define JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA               1 // JVET-AJ0172: Unified reference area of IBC and IntraTMP
#endif
#define JVET_AE0169_BIPREDICTIVE_IBC                      1 // JVET-AE0169: IBC BVP-merge and bi-predictive IBC merge
#define JVET_AA0061_IBC_MBVD                              1 // JVET-AA0061: IBC merge mode with block vector differences
#define JVET_AC0104_IBC_BVD_PREDICTION                    1 // JVET-AC0104: IBC block vector difference prediction (part of JVET-AC0113 Test 3.5a) 

// IntraTMP
#define INTRA_TMP                                         1 // Template matching prediction, includes JVET_V0130_INTRA_TMP, JVET_X0124_TMP_SIGNAL, JVET_AB0130_ITMP_SAMPLING, TMP_FAST_ENC, ENABLE_SIMD_TMP, JVET_W0069_TMP_BOUNDARY, JVET_AB0061_ITMP_BV_FOR_IBC and JVET_AF0079_STORING_INTRATMP
#if INTRA_TMP
#define JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST              1 // JVET-AC0115: Modifications of MTS/LFNST for Intra TMP coded block
#define JVET_AD0086_ENHANCED_INTRA_TMP                    1 // JVET-AD0086: Enhanced intra TMP
#define JVET_AE0077_EXT_INTRATMP                          1 // JVET-AE0077: Extended search areas for intraTMP
#define JVET_AG0136_INTRA_TMP_LIC                         1 // JVET-AG0136: Intra TMP extension to LIC
#define JVET_AG0151_INTRA_TMP_MERGE_MODE                  1 // JVET-AG0151: Intra TMP with merge candidates
#define JVET_AG0152_SGPM_ITMP_IBC                         1 // JVET-AG0152: SGPM with Intra TMP and IBC
#define JVET_AG0146_DIMD_ITMP_IBC                         1 // JVET-AG0146: DIMD with Intra TMP and IBC
#define JVET_AH0055_INTRA_TMP_ARBVP                       1 // JVET-AH0055: AR-BVP for intra TMP merge candidates
#define JVET_AH0200_INTRA_TMP_BV_REORDER                  1 // JVET-AH0200: Intra TMP BV reordering
#define JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT      1 // JVET-AI0129: Intra TMP candidates with overlapping refinement window enhanced.
#define JVET_AL0108_BVG_DIMD                              0 // JVET_AL0108: Block vector guided DIMD
#endif

// Inter
#define NON_ADJACENT_MRG_CAND                             1 // Non-local merge candidates
#define AFFINE_MERGE_CAND_EXT                             1 // Extend number and type of affine merge candidates
#define AFFINE_DMVR                                       1 // Affine DMVR
#define AFFINE_MMVD                                       1 // Affine MMVD, adding offset to all CPMVs
#define AFFINE_MC_ENHANCEMENT                             1 // JVET-AC0158: Pixel based affine motion compensation, JVET-AL0079: aspect of disable chroma inner OBMC for affine block, JVET-AJ0158 test b: high precision MV for affine MC
#define AMVP_MERGE_MODE                                   1 // AMVP-merge mode and related extensions
#define IF_12TAP                                          1 // 12-tap Interpolation filter
#define CMVP                                              1 // Chained Motion Vector prediction for regular and affine merge mode, include JVET_AI0187_TMVP_FOR_CMVP, for adaptive DMVR mode

#define MULTI_PASS_DMVR                                   1 // Multi-pass DMVR and Sample based BDOF
#if MULTI_PASS_DMVR
#define MULTI_PASS_DMVR_EXTENSION                         1 // AD0195, AE0091, AG0067, AI0046, AF0159, Y0089, BDOF_RM_CONSTRAINTS
#define ADAPT_DMVR                                        1 // JVET-X0049: Adaptive DMVR
#endif
#define REFINED_MV_PROPAGATION                            1 // Propagate refined MVs

#define GPM_BASE_CHANGE                                   1 // base GPM changes (encoder changes, normative aspect mainly related to storage of GPM motion vectors)
#if GPM_BASE_CHANGE
#define GPM_EXTENSION                                     1 // JVET-Y0065, JVET-AG0164, JVET-W0097, JVET-AA0058, JVET-AH0314, JVET-AE0046
#define JVET_AJ0107_GPM_SHAPE_ADAPT                       1 // JVET-AJ0107: Test 3.4d, GPM with shape adaptation only applied to regular GPM
#endif

#define JVET_Y0134_TMVP_REFPIC                            1 // JVET-Y0134 reference picture selection for TMVP 

#define ENABLE_OBMC                                       1 // Enable Overlapped Block Motion Compensation
#if ENABLE_OBMC
#define INTRA_OBMC                                        1 // JVET-AJ0161 and JVET-AK0076: Extended OBMC with intra and IBC prediction
#endif

#define INTER_LIC                                         1 // Local Illumination Compensation, AD0213, AG0276, AJ0158
#if INTER_LIC
#define JVET_AG0276_NLIC                                  1 // JVET-AG0276: non-local LIC
#define JVET_AH0314_LIC_INHERITANCE_FOR_MRG               1 // JVET-AH0314: LIC model inheritance for merge modes (regular merge and GPM)
#endif

#define JVET_Z0136_OOB                                    1 // JVET-Z0136 test2.2a: Enhanced bi-prediction with out-of-boundary prediction samples

#define CIIP_EXTENSION                                    1 // Apply PDPC to merge prediction as a new CIIP mode additional to CIIP mode, and replace CIIP intra prediction with TIMD

#define JVET_AA0096_MC_BOUNDARY_PADDING                   1 // JVET-AA0096: motion compensated picture boundary padding

#define INTER_CCCM                                        1 // JVET-AE0059 Inter convolutional cross-component model (Inter CCCM) and Prediction sample fix for inter CCCM and inter CCP merge

#define MULTI_HYP_PRED                                    1 // Multiple hypothesis prediction

#define JVET_AG0098_AMVP_WITH_SBTMVP                      1 // JVET-AG0098: AMVP with SbTMVP mode

// Loop filters
#define DB_PARAM_TID                                      1 // Adjust DB parameters based on temporal ID
#define ALF_IMPROVEMENT                                   1
#if ALF_IMPROVEMENT
#define ALF_APS_ALL_COMBINATION                           1 // CHECK all APS combinations for luma ALF
#define EMBEDDED_APS                                      1 // Embed APS into picture header
#define ALF_LUMA_ALTERNATIVE                              1
#define JVET_AE0139_ALF_IMPROVED_FIXFILTER                1 // JVET-AE0139: Improved ALF fixed filter
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#define JVET_AG0157_ALF_CHROMA_FIXED_FILTER               1 // JVET-AG0157: Fixed filter for chroma ALF
#endif
#define JVET_X0071_ALF_BAND_CLASSIFIER                    1 // JVET-X0071/JVET-X0070: Alternative band classifier for ALF
#define JVET_AD0222_ALF_RESI_CLASS                        1 // JVET-AD0222: More taps for fixed filter outputs
#define JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF           1 // JVET-AA0095: Using samples before deblocking filter for ALF
#define JVET_AG0158_ALF_LUMA_COEFF_PRECISION              1 // JVET-AG0158: adaptive precision for luma ALF coefficients
#define JVET_AJ0188_CODING_INFO_CLASSIFICATION            1 // JVET-AJ0188: Coding Information based Classification for ALF
#define JVET_AI0058_ALF_RELAXED_RDO_LUMA                  1
#define JVET_AK0121_LOOPFILTERS_OFFSET_REFINEMENT         1 // JVET-AK0121: Loop-Filters Offset Refinement
#define JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER            1 // JVET-AD0222: Additional ALF Fixed-Filter
#define JVET_AI0084_ALF_RESIDUALS_SCALING                 1 // JVET-AI0084: non-fixed ALF residuals scaling
#define JVET_AA0095_ALF_MIRRORED_PADDING                  1 // JVET-AA0095: Mirrored Padding for ALF
#define JVET_AK0123_ALF_COEFF_RESTRICTION                 1 // JVET-AK0123: Restrictions on ALF coefficient values
#define JVET_AM0209_CHROMA_ALF_CCALF_REUSE_CTU            0 // JVET-AM0209: Chroma ALF and CCALF with reused CTB control
#define JVET_AK0065_TALF                                  1 // JVET-AK0065: Temporal ALF
#define JVET_AL0153_ALF_CCCM                              1 // JVET-AL0153: ALF-CCCM
#define JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT            1 // JVET-AC0162: ALF using residaul samples as additional inputs
#if JVET_AL0153_ALF_CCCM
#define JVET_AM0063_ALF_CCCM_ADAPTIVE_FACTOR                1 // JVET-AM0063: adaptive factor for ALF-CCCM
#define JVET_AM0063_ALF_CCCM_UPDATED_MULTI_MODELS_STRATEGY  1 // JVET-AM0063: updated multi-models strategy for ALF-CCCM
#endif

#define JVET_X0071_LONGER_CCALF                           1 // JVET-X0071/JVET-X0045: Longer filter for CCALF
#define JVET_AI0166_CCALF_CHROMA_SAO_INPUT                1 // JVET-AI0166: CCALF with Chroma inputs
#define JVET_AH0057_CCALF_COEFF_PRECISION                 1 // JVET-AH0057: adaptive precision for CCALF coefficients
#define JVET_AL0135_CCALF_CROSS_CHROMA_INPUT              1 // JVET-AL0135: CCALF with Cross-Chroma Input
#define JVET_AF0197_CCALF_LUMA_RESI_INPUT                 1 // JVET-AF0197: CCALF with Luma-Residual Input
#endif

#define JVET_V0094_AF0112_BILATERAL_FILTER                1 // JVET_V0094_AF0112_BILATERAL_FILTER: Bilateral filter and JVET-AF0112: Dynamic TU scale factor for BIF with LUTs interpolation
#if JVET_V0094_AF0112_BILATERAL_FILTER
#define JVET_X0071_CHROMA_BILATERAL_FILTER                1 // JVET-X0071/JVET-X0067: Chroma bilateral filter
#endif
#define CCSAO                                             1 // JVET-W0066: Cross-component sample adaptive offset, JVET-Y0106: Edge based classifier for CCSAO, JVET-AE0151: CCSAO with history offsets and extended edge classifiers, JVET-AL0142: CCSAO with reused CTU control

#define JVET_AG0145_ADAPTIVE_CLIPPING                     1 // JVET-AG0145: Adaptive clipping with signalled lower and upper bounds
#if JVET_AG0145_ADAPTIVE_CLIPPING
#define JVET_AI0096_ADAPTIVE_CLIPPING_BIT_DEPTH_FIX       1 // JVET-AI0096: Fix to adaptive clipping for handling bit depths other than 10
#endif

// Transform and coefficient coding
#define JVET_W0119_LFNST_EXTENSION                        1 // JVET-W0119: LFNST extension with large kernel
#if JVET_W0119_LFNST_EXTENSION
#define JVET_AC0130_NSPT                                  1 // JVET-AC0130: NSPT replacing DCT-II + LFNST for certain block shapes
#endif
#if JVET_AC0130_NSPT
#define JVET_AE0086_LARGE_NSPT                            1 // JVET-AE0086: Large NSPT kernels (4x32, 8x32)
#define NSPT_GROUPS                                       1 // JVET-AJ0175_NSPT_FOR_NONREG_MODES + JVET_AL0215_NSPT_SET_FOR_INTRANN
#endif
#define JVET_AG0061_INTER_LFNST_NSPT                      1 // JVET-AG0061: 3.3 Utilizing LFNST/NSPT for inter coding: requires JVET_AA0133_INTER_MTS_OPT
#if JVET_AG0061_INTER_LFNST_NSPT
#define JVET_AH0103_LOW_DELAY_LFNST_NSPT                  1 // JVET-AH0103: Low-delay configurations for LFNST/NSPT
#define JVET_AI0050_INTER_MTSS                            1 // JVET-AI0050: Multiple LFNST/NSPT kernel set selection for GPM coded block
#define JVET_AI0050_SBT_LFNST                             1 // JVET-AI0050: Enable LFNST/NSPT for SBT coded block
#endif
#define MIP_DIMD_LFNST                                    1 // Alternative to JVET_AB0067_MIP_DIMD_LFNST
#define JVET_AK0064_CCP_LFNST_NSPT                        1 // JVET-AK0064: LFNST/NSPT set derivation for CCP coded block
#define JVET_AK0217_INTRA_MTSS                            1 // JVET-AK0217: Multiple transform set selection for intra LFNST/NSPT with subsampled DIMD

#define JVET_AE0102_LFNST_CTX                             1 // JVET-AE0102: Context modelling for transform coefficients for LFNST/NSPT
#define JVET_AG0100_TRANSFORM_COEFFICIENT_CODING          1 // JVET-AG0100: 3.2b Transform coefficient coding
#define JVET_AG0143_INTER_INTRA                           1 // JVET-AG0143: 3.1c CABAC inter/intra model switch
#define JVET_AE0125_SHIFT_QUANTIZATION_CENTER             1 // JVET-AE0125: Shifting quantization center
#define JVET_W0103_INTRA_MTS                              1 // JVET-W0103: Enhanced intra MTS
#if JVET_W0103_INTRA_MTS
#define JVET_Y0142_ADAPT_INTRA_MTS                        1 // JVET-Y0142: Adaptive Intra MTS
#define JVET_Y0142_ADAPT_INTRA_MTS_SPS                    1
#endif
#define JVET_AA0133_INTER_MTS_OPT                         1 // JVET-AA0133: inter MTS optimization
#define JVET_AJ0260_SBT_CORNER_MODE                       1 // JVET-AJ0260: Corner mode for SBT
#define JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION            1 // JVET-AK0187: Extended Implicit MTS
#define SIGN_PREDICTION                                   1 // Transform coefficients sign prediction
#if SIGN_PREDICTION
#define JVET_Y0141_SIGN_PRED_IMPROVE                      1 // JVET-Y0141 test3: Sign prediction improvement
#if JVET_Y0141_SIGN_PRED_IMPROVE
#define JVET_Y0141_SIGN_PRED_IMPROVE_DEP                  1 // Sign area dependency on QP and resolution for JVET-Y0141 test3
#endif
#define JVET_AD0105_ASPECT1_NUM_SIGN_PRED_BY_QP           1 // JVET-AD0105 Aspect1: NumSignPred based on QP
#endif
#define JVET_AK0097_LAST_POS_SIGNALING                    1 // JVET-AK0097: Secondary prefix in last XY binarization
#endif

//Entropy coding

#define CABAC_EXTENSION                                   1

#if CABAC_EXTENSION
#define CABAC_UNUSED_CTX                                  1 // currently unused contexts
#define CABAC_2B_REMOVED_CTX                              1 // not used contexts, can be removed

#define EC_HIGH_PRECISION                                 1 // CABAC high precision
#define SLICE_TYPE_WIN_SIZE                               1 // Context window initialization based on slice type
#define JVET_Z0135_TEMP_CABAC                             1 // JVET-Z0135 Test 4.3b: Temporal CABAC, weighted states, windows adjustment
#define JVET_Z0135_WIN_WEIGHT                             1 // JVET-Z0135 Test 4.3b: Temporal CABAC, weighted states, windows adjustment
#define JVET_AG0196_WINDOWS_OFFSETS_SLICETYPE             1 // JVET-AG0196 5.2: window offsets per slice type
#define JVET_AH0176_LOW_DELAY_B_CTX                       1 // JVET-AH0176 6.1: context initialization for B-slice
#define JVET_AG0196_CABAC_RETRAIN                         0 // JVET-AG0196 5.1 bin dumper
#define JVET_AG0117_CABAC_SPATIAL_TUNING                  1 // JVET-AG0117 5.3: spatial CABAC tuning
#endif

// Tools extensions
#if TOOLS_EXTENSIONS
#define REMOVE_VPDU                                       1 // Remove VPDU restriction on BT/TT splitting
#define AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE             1 // Search enhancement for affine parameter refinement
#define SBT_ENC                                           1 // Enable SBT for 64-size blocks and above
#define JVET_AC0105_DIRECTIONAL_PLANAR                    1 // JVET-AC0105: Directional planar
#define JVET_AG0135_AFFINE_CIIP                           0 // JVET-AG0135: CIIP with affine prediction
#define JVET_AK0059_MDIP                                  1 // JVET-AK0059: MDIP and excluding intra modes
#if JVET_AK0059_MDIP
#define JVET_AK0059_MDIP_ADD_RDO                          1 // add conditional 1 RDO from ECM 
#endif
#if ENABLE_OBMC
#define JVET_AL0079_AFFINE_MC_OBMC_CONDITION              0 // JVET-AL0079: aspect of 1. always apply OBMC to affine block meets BDOF condition; 2: remove OBMC dependency for pixel affine MC
#endif
#define JVET_AJ0097_BDOF_LDB                              1 // JVET-AJ0097: BDOF for low-delay pictures
#if JVET_AJ0097_BDOF_LDB
#define JVET_AL0081_BDOF_LDB_MV_REFINE                    1 // JVET-AL0081: Extended BDOF usage for MV refinement
#endif
#define JVET_AL0160_SBSMVP                                1 // JVET-AL0160: subblock based spatial motion vector prediction
#define JVET_AL0214_MV_REFINEMENT_FOR_TMVP                1 // JVET-AL0214 : MV refinement for TMVP
#define JVET_AI0183_MVP_EXTENSION                         1 // JVET-AI0183: MVP extension
#define JVET_X0056_DMVD_EARLY_TERMINATION                 0 // JVET-X0056: Early termination for DMVR and TM
#define JVET_AB0078_AMVPMERGE_LDB                         1 // JVET-AB0078: Enabling AmvpMerge for low delay picture
#if TMRL
#define TMRL_CHROMA                                       0 // Template-based Multiple Reference Line for chroma
#endif
#define JVET_W0103_INTRA_MTS_ENC                          1 // Increased the number of candidates for MTS
#define INCREASED_AFFINE_MERGE_CAND_NUM                   1 // Increased the number of affine merge candidates
#define JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE           1 // JVET-AI0185 adaptive cost function selection in merge mode
#define JVET_AJ0085_SUBBLOCK_MERGE_MODE_EXTENSION         1 // JVET-AJ0085: subblock merge mode extension
#define JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS           1 // JVET-AD0182: adaptive affine DMVR mode extension part
#endif

#if LOSSY_INTRA_SPEEDUP
#define CHROMA_INTRA_SPEEDUP                              1 // Skip chroma intra RDO when luma RD cost is high
#define ADAPT_SKIP_INTRA                                  1 // Skip intra adaptively
#define MRL_FAST                                          0 // Fast encoder for MRL
#define INTRATMP_FAST                                     1 // Fast encoder for IntraTMP
#define SKIP_IBC_BY_INTRATMP                              1 // Skip IBC encoder search by checking IntraTMP cost 
#define REMOVE_INTRATMP_FLM                               1 // Remove IntraTMP FLM mode
#if DIMD && TIMD
#define TIMDM_OBIC_OPT                                    1 // TIMD Merge & OBIC OFF, skip non-blended DIMD, conditional RDO increase
#define MIP_ENC_OPT                                       1 // Remove MIP Encoder bias towards MIP
#endif
#endif

#if LOSSY_INTER_SPEEDUP
#define FAST_AFFINE_ME                                    0 // Affine Motion Estimation Speedup
#define AFFINE_MMVD_FAST_MC                               0 // Fast MC for affine MMVD
#define SPEEDUP_PIXEL_AFFINE_MC                           1 // Disable JVET_AC0158 pixel affine MC for affine MMVD mode
#define AFFINE_ENC_OPT                                    0 // Affine encoder optimization
#if GPM_EXTENSION
#define SPEEDUP_GPM_MMVD                                  0 // skip GPM MMVD based on gradient threshold
#define GPM_MMVD_SAD_USE_SHORT_TAP                        0 // Use shorter MC filter tap for GPM-MMVD at SAD stage
#endif
#define SPEEDUP_OOB_IN_BDOF                               0 // JVET_Z0136_OOB Speedup in BDOF
#define SPEEDUP_BDOF_INCREASED_DIST_THR                   0 // Increased SAD based distortion threshold for more early exits
#define SPEEDUP_BDOF_BILINEAR_MC                          0 // use Bilinear IF for BDOF MV refinement MC
#define SPEEDUP_BDMVR_SQUARE_SEARCH                       0 // reduce square int pel search iteration number from 26 to 4
#define ADAPT_DMVR_FAST_TERMINATE                         0 // Fast algorithm for adaptive DMVR mode
#define ADAPT_DMVR_CANDNUM                                0 // Better tradeoff of the maximum candidate number for adaptive DMVR mode
#define SPEEDUP_AFFINE_DMVR                               0 // block size constraint for applying Affine dmvr
#define MERGE_SATD_SKIP_OBMC                              1 // Skip OBMC in merge SATD stage (except for CIIP, wherein OBMC need to be performed before blending with intra predictor)
#define MERGE_RDO_SPEED_UP                                1 // Speed up the merge rdo decision process
#define SKIP_ZERO_PAD_CAND                                1 // Skip the encoder search for zero padded merge candidates
#define BCW_LIC_COMBO_OFF                                 0 // Disable the combination of Lic and Bcw
#define LIC_AMVP_SPEEDUP                                  0 // Skip LIC based on neighbor block's LIC flag value
#define OBMC_MVD_BASED_SPEED_UP                           0 // Disable the sample level early exit condition for OBMC + Disable OBMC for SubCU sub-block boundary if the MVD of current and neighbour < Th
#define OBMC_MI_BASED_BEST_NBR                            0 // Select a single best neighbor for subCu OBMC using motion info comparisons
#define AMVR_ENC_OPT                                      0 // Encoder optimization for AMVR
#define HIST_AFF_CLEANUP                                  1 // History based affine candidates only applied in affine merge
#endif

#if LOSSY_TRANSFORM_COEFFICIENTS_SPEEDUP
#define TCQ_SPEEDUP_NEAR0                                 1 //TCQ speedup near 0 coeffs, from vvenc
#endif


#if LOSSLESS_SPEEDUP
// This category is intended for lossless speedups. If the speedup is lossy or changes bitstream, please put it under the SPEEDUP category.
#define ENABLE_SIMD_OPT_ANG_INTRA_PRED                    1 // SIMD for angular intra predictions
#define PREDICTION_CACHE_STRUCT_OF_ARRAYS                 1 // Improvements to intra prediction cache: pool for entries and struct-of-arrays memory layout
#if ENABLE_OBMC
#define OBMC_BLOCK_DIFF_CODE_OPT                          1 // code optimizations comparisons of block difference in the OBMC process
#else
#define OBMC_BLOCK_DIFF_CODE_OPT                          0 // code optimizations comparisons of block difference in the OBMC process
#endif
#define INTRA_CHROMA_PREDICTOR_REUSE                      1 // Fix on predictors reuse in intra chroma modes
#define DDCCP_CCP_MODEL_STORAGE_FIX                       1 // Fix on DDCCP CCP model storage at encoder
#define PDP_STORAGE                                       1 // Add PDP Storage for reuse 
#endif

// Software extensions
#define JVET_AJ0237_INTERNAL_12BIT                        1 // JVET-AJ0237: Modifications for better operation at 12-bit internal bitdepth
#if DIMD
#define DIMD_FOR_TRANSFORM                                1 // VIPM derived through HoG ("DIMD"), just DIMD core functions
#endif
#define ENABLE_BILINEAR_IF                                1 // Enable the functions of 2-tap bilinear interpolation filter
#if JVET_AC0104_IBC_BVD_PREDICTION
#define ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS          1 // Enable the common functions of inter template matching
#endif
#define ENABLE_AMVP_INFO_CACHE                            1 // Enable caching for AMVP candidate lists
#if JVET_V0094_AF0112_BILATERAL_FILTER
#define ENABLE_SIMD_BILATERAL_FILTER                      1
#if JVET_X0071_CHROMA_BILATERAL_FILTER
#define JVET_X0071_CHROMA_BILATERAL_FILTER_ENABLE_SIMD    1
#endif
#endif

#define TCQ_8STATES                                       1 // DQ 8 states

#define MCTF_IMPROVEMENTS                                 1 // 1) define m_unitSize = 16 , 2) use 12tap inter mc filter in MCTF (6 in VTM), 3) reuse inter filter function (with simd)
#define BIM_IMPROVEMENTS_FOR_LAMBDA_ADAPTATION            1 // set BIM = 2 enables only lambda adaptation using the QP offset derived from BIM
// clang-format off

#if IF_12TAP
#define JVET_AE0150_SMALL_SCALE_RPR_FILTERS               0
#endif

//########### place macros to be removed in next cycle below this line ###############



//########### place macros to be be kept below this line ###############

#ifndef JVET_AJ0151_DSC_SEI
#define JVET_AJ0151_DSC_SEI   0                      // Digitally signed content signing and verification (requires OpenSSL v3)
#endif

#define GDR_ENABLED    1

#if GDR_ENABLED
#define GDR_LEAK_TEST  0
#define GDR_ENC_TRACE  0
#define GDR_DEC_TRACE  0
#endif

#define JVET_S0257_DUMP_360SEI_MESSAGE                    1 // Software support of 360 SEI messages

#define JVET_R0164_MEAN_SCALED_SATD                       1 // JVET-R0164: Use a mean scaled version of SATD in encoder decisions

#define JVET_M0497_MATRIX_MULT                            0 // 0: Fast method; 1: Matrix multiplication

#define APPLY_SBT_SL_ON_MTS                               1 // apply save & load fast algorithm on inter MTS when SBT is on

#define REUSE_CU_RESULTS                                  1
#if REUSE_CU_RESULTS
#if !CONVERT_NUM_TU_SPLITS_TO_CFG
#define REUSE_CU_RESULTS_WITH_MULTIPLE_TUS                1
#endif
#endif

#ifndef JVET_J0090_MEMORY_BANDWITH_MEASURE
#define JVET_J0090_MEMORY_BANDWITH_MEASURE                0
#endif

#ifndef EXTENSION_360_VIDEO
#define EXTENSION_360_VIDEO                               0   ///< extension for 360/spherical video coding support; this macro should be controlled by makefile, as it would be used to control whether the library is built and linked
#endif

#ifndef EXTENSION_HDRTOOLS
#define EXTENSION_HDRTOOLS                                0 //< extension for HDRTools/Metrics support; this macro should be controlled by makefile, as it would be used to control whether the library is built and linked
#endif

#define JVET_O0756_CONFIG_HDRMETRICS                      1
#if EXTENSION_HDRTOOLS
#define JVET_O0756_CALCULATE_HDRMETRICS                   1
#endif

#define DISABLE_PRE_POST_FILTER_FOR_IDR_CRA               1
#define ENABLE_USER_DEFINED_WEIGHTS                       0 // User can specify weights for both current and previous picture, such that their sum = 1


// clang-format on

// ====================================================================================================================
// General settings
// ====================================================================================================================

#ifndef ENABLE_TRACING
#define ENABLE_TRACING                                    0 // DISABLE by default (enable only when debugging, requires 15% run-time in decoding) -- see documentation in 'doc/DTrace for NextSoftware.pdf'
#endif

#if ENABLE_TRACING
#define K0149_BLOCK_STATISTICS                            1 // enables block statistics, which can be analysed with YUView (https://github.com/IENT/YUView)
#if K0149_BLOCK_STATISTICS
#define BLOCK_STATS_AS_CSV                                0 // statistics will be written in a comma separated value format. this is not supported by YUView
#endif
#endif

#define WCG_EXT                                           1
#define WCG_WPSNR                                         WCG_EXT

#define KEEP_PRED_AND_RESI_SIGNALS                        ENABLE_TRACING

#ifndef GREEN_METADATA_SEI_ENABLED
#define GREEN_METADATA_SEI_ENABLED 0 //JVET-AB0072: Analyser for the Green Metadata SEI
#endif

// ====================================================================================================================
// Debugging
// ====================================================================================================================

// most debugging tools are now bundled within the ENABLE_TRACING macro -- see documentation to see how to use

#define PRINT_MACRO_VALUES                                1 ///< When enabled, the encoder prints out a list of the non-environment-variable controlled macros and their values on startup


// TODO: rename this macro to DECODER_DEBUG_BIT_STATISTICS (may currently cause merge issues with other branches)
// This can be enabled by the makefile
#ifndef RExt__DECODER_DEBUG_BIT_STATISTICS
#define RExt__DECODER_DEBUG_BIT_STATISTICS                0 ///< 0 (default) = decoder reports as normal, 1 = decoder produces bit usage statistics (will impact decoder run time by up to ~10%)
#endif

#ifndef RExt__DECODER_DEBUG_TOOL_MAX_FRAME_STATS
#define RExt__DECODER_DEBUG_TOOL_MAX_FRAME_STATS         (1 && RExt__DECODER_DEBUG_BIT_STATISTICS )   ///< 0 (default) = decoder reports as normal, 1 = decoder produces max frame bit usage statistics
#endif

#define TR_ONLY_COEFF_STATS                              (1 && RExt__DECODER_DEBUG_BIT_STATISTICS )   ///< 0 combine TS and non-TS decoder debug statistics. 1 = separate TS and non-TS decoder debug statistics.
#define EPBINCOUNT_FIX                                   (1 && RExt__DECODER_DEBUG_BIT_STATISTICS )   ///< 0 use count to represent number of calls to decodeBins. 1 = count and bins for EP bins are the same.

#ifndef RExt__DECODER_DEBUG_TOOL_STATISTICS
#define RExt__DECODER_DEBUG_TOOL_STATISTICS               0 ///< 0 (default) = decoder reports as normal, 1 = decoder produces tool usage statistics
#endif

#if RExt__DECODER_DEBUG_BIT_STATISTICS || RExt__DECODER_DEBUG_TOOL_STATISTICS
#define RExt__DECODER_DEBUG_STATISTICS                    1
#endif

// ====================================================================================================================
// Tool Switches - transitory (these macros are likely to be removed in future revisions)
// ====================================================================================================================

#define DECODER_CHECK_SUBSTREAM_AND_SLICE_TRAILING_BYTES  1 ///< TODO: integrate this macro into a broader conformance checking system.
                                                            // To use this capability enable config parameter LambdaFromQpEnable

// ====================================================================================================================
// Tool Switches
// ====================================================================================================================


// This can be enabled by the makefile
#ifndef RExt__HIGH_BIT_DEPTH_SUPPORT
#define RExt__HIGH_BIT_DEPTH_SUPPORT                      0 ///< 0 (default) use data type definitions for 8-10 bit video, 1 = use larger data types to allow for up to 16-bit video (originally developed as part of N0188)
#endif

// SIMD optimizations
#define SIMD_ENABLE                                       1                                                 ///< Enable SIMD optimizations if available on compilation environment
#ifdef TARGET_SIMD_X86
#define ENABLE_SIMD_OPT                                   SIMD_ENABLE                                       ///< SIMD optimizations, no impact on RD performance
#else
#define ENABLE_SIMD_OPT                                   0                                                 ///< SIMD optimizations, no impact on RD performance
#endif
#define ENABLE_SIMD_OPT_MCIF                            ( 1 && ENABLE_SIMD_OPT )                            ///< SIMD optimization for the interpolation filter, no impact on RD performance
#define ENABLE_SIMD_OPT_BUFFER                          ( 1 && ENABLE_SIMD_OPT )                            ///< SIMD optimization for the buffer operations, no impact on RD performance
#define ENABLE_SIMD_OPT_DIST                            ( 1 && ENABLE_SIMD_OPT )                            ///< SIMD optimization for the distortion calculations(SAD,SSE,HADAMARD), no impact on RD performance
#define ENABLE_SIMD_OPT_AFFINE_ME                       ( 1 && ENABLE_SIMD_OPT )                            ///< SIMD optimization for affine ME, no impact on RD performance
#define ENABLE_SIMD_OPT_ALF                             ( 1 && ENABLE_SIMD_OPT )                            ///< SIMD optimization for ALF
#define ENABLE_SIMD_OPT_IBC                             ( 1 && ENABLE_SIMD_OPT )                            ///< SIMD optimization for IBC
#define ENABLE_SIMD_OPT_ALF_CHOLESKY                    ( 1 && ENABLE_SIMD_OPT_ALF && ENABLE_SIMD_OPT )     ///< SIMD for Cholesky Decomposition in ALF, no impact on RD performance, introduced in JVET-AK0123
#if ENABLE_SIMD_OPT_MCIF
#define IF_12TAP_SIMD                                   ( 1 && IF_12TAP )                                   ///< SIMD implementation for 12-tap IF
#endif
#if ENABLE_SIMD_OPT_BUFFER
#define ENABLE_SIMD_OPT_BCW                               1                                                 ///< SIMD optimization for Bcw
#endif

// End of SIMD optimizations


#define RDOQ_CHROMA_LAMBDA                                1 ///< F386: weighting of chroma for RDOQ

#define W0038_CQP_ADJ                                     1 ///< chroma QP adjustment based on TL, CQPTLAdjustEnabled is set to 1;

#define SHARP_LUMA_DELTA_QP                               1 ///< include non-normative LCU deltaQP and normative chromaQP change
#define ER_CHROMA_QP_WCG_PPS                              1 ///< Chroma QP model for WCG used in Anchor 3.2
#define ENABLE_QPA                                        1 ///< Non-normative perceptual QP adaptation according to JVET-H0047 and JVET-K0206. Deactivated by default, activated using encoder arguments --PerceptQPA=1 --SliceChromaQPOffsetPeriodicity=1
#define ENABLE_QPA_SUB_CTU                              ( 1 && ENABLE_QPA ) ///< when maximum delta-QP depth is greater than zero, use sub-CTU QPA


#define RDOQ_CHROMA                                       1 ///< use of RDOQ in chroma


// ====================================================================================================================
// Derived macros
// ====================================================================================================================

#if RExt__HIGH_BIT_DEPTH_SUPPORT
#define FULL_NBIT                                         1 ///< When enabled, use distortion measure derived from all bits of source data, otherwise discard (bitDepth - 8) least-significant bits of distortion
#define RExt__HIGH_PRECISION_FORWARD_TRANSFORM            1 ///< 0 use original 6-bit transform matrices for both forward and inverse transform, 1 (default) = use original matrices for inverse transform and high precision matrices for forward transform
#define JVET_V0106_DEP_QUANT_ENC_OPT                      1 ///< 0 use original g_goRiceBits[4][32] LUT for codeword length estimation at encoder, 1 (default) use extended g_goRiceBits[16][64] LUT for codeword length estimation at encoder
#else
#define FULL_NBIT                                         1 ///< When enabled, use distortion measure derived from all bits of source data, otherwise discard (bitDepth - 8) least-significant bits of distortion
#define RExt__HIGH_PRECISION_FORWARD_TRANSFORM            0 ///< 0 (default) use original 6-bit transform matrices for both forward and inverse transform, 1 = use original matrices for inverse transform and high precision matrices for forward transform
#define JVET_V0106_DEP_QUANT_ENC_OPT                      0 ///< 0 (default) use original g_goRiceBits[4][32] LUT for codeword length estimation at encoder, 1 - use extended g_goRiceBits[16][64] LUT for codeword length estimation at encoder
#endif

#if FULL_NBIT
#define DISTORTION_PRECISION_ADJUSTMENT(x)                0
#else
#define DISTORTION_ESTIMATION_BITS                        8
#define DISTORTION_PRECISION_ADJUSTMENT(x)                ((x>DISTORTION_ESTIMATION_BITS)? ((x)-DISTORTION_ESTIMATION_BITS) : 0)
#endif

// ====================================================================================================================
// Error checks
// ====================================================================================================================

#if ((RExt__HIGH_PRECISION_FORWARD_TRANSFORM != 0) && (RExt__HIGH_BIT_DEPTH_SUPPORT == 0))
#error ERROR: cannot enable RExt__HIGH_PRECISION_FORWARD_TRANSFORM without RExt__HIGH_BIT_DEPTH_SUPPORT
#endif

#if JVET_AK0217_INTRA_MTSS && !MIP_DIMD_LFNST
#error ERROR: JVET_AK0217_INTRA_MTSS requires MIP_DIMD_LFNST
#endif
#if JVET_AK0217_INTRA_MTSS && INTRA_TMP && !JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
#error ERROR: JVET_AK0217_INTRA_MTSS requires JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST for IntraTMP
#endif

// ====================================================================================================================
// Named numerical types
// ====================================================================================================================

#if RExt__HIGH_BIT_DEPTH_SUPPORT
typedef       int             Pel;               ///< pixel type
typedef       int64_t         TCoeff;            ///< transform coefficient
typedef       int             TMatrixCoeff;      ///< transform matrix coefficient
typedef       int16_t         TFilterCoeff;      ///< filter coefficient
typedef       int64_t         Intermediate_Int;  ///< used as intermediate value in calculations
typedef       uint64_t        Intermediate_UInt; ///< used as intermediate value in calculations
#if SIGN_PREDICTION
typedef       int8_t          TSignPredCoef;     ///< transform coefficient used in Sign Prediction
#endif
#else
typedef       int16_t         Pel;               ///< pixel type
typedef       int             TCoeff;            ///< transform coefficient
typedef       int16_t         TMatrixCoeff;      ///< transform matrix coefficient
typedef       int16_t         TFilterCoeff;      ///< filter coefficient
typedef       int             Intermediate_Int;  ///< used as intermediate value in calculations
typedef       uint32_t        Intermediate_UInt; ///< used as intermediate value in calculations
#if SIGN_PREDICTION
typedef       int16_t         TSignPredCoef;     ///< transform coefficient used in Sign Prediction
#endif
#endif

typedef       uint64_t        SplitSeries;       ///< used to encoded the splits that caused a particular CU size
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
typedef       uint64_t        ModeTypeSeries;    ///< used to encoded the ModeType at different split depth
#endif

typedef       uint64_t        Distortion;        ///< distortion measurement

using TileIdx = uint16_t;

// ====================================================================================================================
// Enumeration
// ====================================================================================================================

#if defined(TOOLS)
template<typename T> static inline constexpr T operator|(T lhs, T rhs) { using UT = std::underlying_type_t<T>; return static_cast<T>(static_cast<UT>(lhs) | static_cast<UT>(rhs)); }
template<typename T> static inline constexpr T operator&(T lhs, T rhs) { using UT = std::underlying_type_t<T>; return static_cast<T>(static_cast<UT>(lhs) & static_cast<UT>(rhs)); }
#endif
// casts enum to underlying integer type
template<typename E> constexpr typename std::underlying_type<E>::type to_underlying(E e) noexcept
{
  return static_cast<typename std::underlying_type<E>::type>(e);
}

// array indexed by an enum type
template<class T, class E> struct EnumArray : public std::array<T, to_underlying(E::NUM)>
{
  using base            = std::array<T, to_underlying(E::NUM)>;
  using size_type       = E;
  using reference       = T &;
  using const_reference = const T &;

public:
  constexpr EnumArray() : base() {}
  constexpr EnumArray(std::initializer_list<T> l)
  {
    size_t j = 0;
    for (const auto &i: l)
    {
      base::at(j++) = i;
    }
  }

  reference                 operator[](size_type e) { return base::operator[](to_underlying(e)); }
  constexpr const_reference operator[](size_type e) const { return base::operator[](to_underlying(e)); }
};

#if JVET_AA0096_MC_BOUNDARY_PADDING
enum PadDirection
{
  PAD_TOP           = 0,
  PAD_BOTTEM        = 1,
  PAD_RIGHT         = 2,
  PAD_LEFT          = 3,
  MAX_PAD_DIRECTION = 4
};
#endif

#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
enum IbcBvStatus
{
  IBC_BV_INVALID,
  IBC_BV_VALID,
  IBC_INT_BV_VALID
};
#endif

enum class ApsType : uint8_t
{
  ALF = 0,
  LMCS,
  SCALING_LIST,
#if JVET_AK0065_TALF
  TALF,
#endif
  NUM
};

enum QuantFlags
{
  Q_INIT           = 0x0,
  Q_USE_RDOQ       = 0x1,
  Q_RDOQTS         = 0x2,
  Q_SELECTIVE_RDOQ = 0x4,
};

enum class TransType
{
  DCT2 = 0,
  DCT8,
  DST7,
#if JVET_W0103_INTRA_MTS
  DCT5,
  DST4,
  DST1,
  IDTR,
#endif
#if JVET_AA0133_INTER_MTS_OPT
  KLT0,
  KLT1,
#endif
  NUM
};

enum class MtsType : int8_t
{
  NONE      = -1,
  DCT2_DCT2 = 0,
  SKIP,
  DST7_DST7,
  DCT8_DST7,
  DST7_DCT8,
  DCT8_DCT8,
#if JVET_Y0142_ADAPT_INTRA_MTS
  MTS_CAND5,
  MTS_CAND6,
#endif
#if JVET_AG0061_INTER_LFNST_NSPT
  MTS_NUM,
  LFNST_SET0_IDX0 = MTS_NUM,
  LFNST_SET0_IDX1,
#if JVET_W0119_LFNST_EXTENSION
  LFNST_SET0_IDX2,
#endif
#if JVET_AI0050_INTER_MTSS
  LFNST_SET1_IDX0,
  LFNST_SET1_IDX1,
#if JVET_W0119_LFNST_EXTENSION
  LFNST_SET1_IDX2,
#endif
#endif
#endif
  NUM
};

#if SIGN_PREDICTION
enum SignType : uint8_t
{
  BYPASS   = 0,
  POSITIVE = 1,
  NEGATIVE = 2,
  HIDDEN   = 3,
};
#endif

static inline constexpr int operator-(const MtsType &a, const MtsType &b)
{
  return to_underlying(a) - to_underlying(b);
}

static inline constexpr MtsType operator+(const MtsType &a, int b)
{
  return static_cast<MtsType>(to_underlying(a) + b);
}

static inline MtsType operator++(MtsType &a, int)
{
  MtsType b = a;

  a = static_cast<MtsType>(to_underlying(a) + 1);

  return b;
}

typedef std::pair<MtsType, bool> TrMode;
typedef std::pair<int, int>      TrCost;

enum SbtIdx
{
  SBT_OFF_DCT  = 0,
  SBT_VER_HALF = 1,
  SBT_HOR_HALF = 2,
  SBT_VER_QUAD = 3,
  SBT_HOR_QUAD = 4,
#if JVET_AJ0260_SBT_CORNER_MODE
  SBT_QUAD,
  SBT_QUARTER,
#endif
  NUMBER_SBT_IDX,
  SBT_OFF_MTS, //note: must be after all SBT modes, only used in fast algorithm to discern the best mode is inter EMT
};

enum SbtPos
{
  SBT_POS0 = 0,
  SBT_POS1 = 1,
  NUMBER_SBT_POS
};

enum SbtMode
{
  SBT_VER_H0 = 0,
  SBT_VER_H1 = 1,
  SBT_HOR_H0 = 2,
  SBT_HOR_H1 = 3,
  SBT_VER_Q0 = 4,
  SBT_VER_Q1 = 5,
  SBT_HOR_Q0 = 6,
  SBT_HOR_Q1 = 7,
#if JVET_AJ0260_SBT_CORNER_MODE
  SBT_Q0,
  SBT_Q1,
  SBT_Q2,
  SBT_Q3,
  SBT_QT0,
  SBT_QT1,
  SBT_QT2,
  SBT_QT3,
#endif
  NUMBER_SBT_MODE
};

enum class BdpcmMode : uint8_t
{
  NONE = 0,
  HOR,
  VER
};

#if JVET_AC0105_DIRECTIONAL_PLANAR
enum class PlanarMode : uint8_t
{
  PLANAR = 0,
  PLANAR_HOR = 1,
  PLANAR_VER = 2,
  NUMBER_PLANAR_MODE
};
#endif

/// supported slice type
enum SliceType
{
  B_SLICE               = 0,
  P_SLICE               = 1,
  I_SLICE               = 2,
#if CABAC_EXTENSION
  L_SLICE = 3,
  NUMBER_OF_SLICE_TYPES = 4
#else
  NUMBER_OF_SLICE_TYPES = 3
#endif
};

// chroma formats (according to how the monochrome or the color planes are intended to be coded)
enum class ChromaFormat : uint8_t
{
#if JVET_AL0153_ALF_CCCM
  _420_CHROMA_ONLY = 5,
  _422_CHROMA_ONLY = 6,
  _444_CHROMA_ONLY = 7,
#endif
  _400 = 0,
  _420,
  _422,
  _444,
  NUM,
  UNDEFINED = NUM
};

#if JVET_AL0153_ALF_CCCM
inline bool isChromaOnly(ChromaFormat _chromaFormat)
{
  return _chromaFormat == ChromaFormat::_420_CHROMA_ONLY || _chromaFormat == ChromaFormat::_422_CHROMA_ONLY || _chromaFormat == ChromaFormat::_444_CHROMA_ONLY;
}

inline ChromaFormat mappedChromaFormat(ChromaFormat _chromaFormat)
{
  if (_chromaFormat == ChromaFormat::_420_CHROMA_ONLY)
  {
    return ChromaFormat::_420;
  }
  else if (_chromaFormat == ChromaFormat::_422_CHROMA_ONLY)
  {
    return ChromaFormat::_422;
  }
  else if (_chromaFormat == ChromaFormat::_444_CHROMA_ONLY)
  {
    return ChromaFormat::_444;
  }
  else
  {
    return _chromaFormat;
  }
}

inline ChromaFormat mappedChromaOnlyFormat(ChromaFormat _chromaFormat)
{
  if (_chromaFormat == ChromaFormat::_420)
  {
    return ChromaFormat::_420_CHROMA_ONLY;
  }
  else if (_chromaFormat == ChromaFormat::_422)
  {
    return ChromaFormat::_422_CHROMA_ONLY;
  }
  else if (_chromaFormat == ChromaFormat::_444)
  {
    return ChromaFormat::_444_CHROMA_ONLY;
  }
  else
  {
    return _chromaFormat;
  }
}
#endif

enum class Chroma420LocType : uint8_t
{
  LEFT,
  CENTER,
  TOP_LEFT,
  TOP,
  BOTTOM_LEFT,
  BOTTOM,
  UNSPECIFIED,
  NUM,
};

enum class ChannelType : uint8_t
{
  LUMA   = 0,
  CHROMA = 1,
  NUM
};

#if INTRA_TMP
enum class RefTemplateType : uint8_t
{
  L_SHAPE_TEMPLATE = 1,
  LEFT_TEMPLATE    = 2,
  ABOVE_TEMPLATE   = 3,
  NO_TEMPLATE      = 4
};
#if JVET_AD0086_ENHANCED_INTRA_TMP
enum class TmpSubPelDirType : uint8_t
{
  LEFT_POS         = 0,
  RIGHT_POS        = 1,
  ABOVE_POS        = 2,
  BOTTOM_POS       = 3,
  ABOVE_LEFT_POS   = 4,
  ABOVE_RIGHT_POS  = 5,
  LEFT_BOTTOM_POS  = 6,
  RIGHT_BOTTOM_POS = 7,
};
#endif
#endif

static inline ChannelType operator++(ChannelType &ch, int)
{
  ChannelType r = ch;

  ch = static_cast<ChannelType>(static_cast<int>(ch) + 1);
  return r;
}

static constexpr auto MAX_NUM_CHANNEL_TYPE = to_underlying(ChannelType::NUM);

#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
enum TreeType
{
  TREE_D = 0, //default tree status (for single-tree slice, TREE_D means joint tree; for dual-tree I slice, TREE_D means TREE_L for luma and TREE_C for chroma)
  TREE_L = 1, //separate tree only contains luma (may split)
  TREE_C = 2, //separate tree only contains chroma (not split), to avoid small chroma block
};

enum ModeType
{
  MODE_TYPE_ALL = 0, //all modes can try
  MODE_TYPE_INTER = 1, //can try inter
  MODE_TYPE_INTRA = 2, //can try intra, ibc, palette
};
#endif

enum ComponentID
{
  COMPONENT_Y         = 0,
#if CCSAO
  MAX_NUM_LUMA_COMP   = 1,
#endif
  COMPONENT_Cb        = 1,
  COMPONENT_Cr        = 2,
  MAX_NUM_COMPONENT   = 3,
  JOINT_CbCr          = MAX_NUM_COMPONENT,
  MAX_NUM_TBLOCKS     = MAX_NUM_COMPONENT
};
#if NN_COMMON_SPS
enum NnlfUnifiedInferGranularity
{
  NNLF_UNIFIED_INFER_GRANULARITY_SMALL   = 0,   // half size
  NNLF_UNIFIED_INFER_GRANULARITY_BASE    = 1,   // specified in SPS
  NNLF_UNIFIED_INFER_GRANULARITY_LARGE   = 2,   // double size
  MAX_NUM_NNLF_UNIFIED_INFER_GRANULARITY = 3
};
#endif

#if NN_COMMON_API
enum NNInputType
{
  NN_INPUT_REC = 0,
  NN_INPUT_PRED = 1,
  NN_INPUT_PARTITION = 2,
  NN_INPUT_BS = 3,
  NN_INPUT_GLOBAL_QP = 4,
  NN_INPUT_LOCAL_QP = 5,
  NN_INPUT_SLICE_TYPE = 6,
  NN_INPUT_IPB = 7,
  NN_INPUT_REF_LIST_0,
  NN_INPUT_REF_LIST_1,
#if JVET_AJ0124_QP_BLOCK
  NN_INPUT_LOCAL_QP_BLOCK,
#endif
  MAX_NUM_NN_INPUT
};

enum class NNLFUnifiedID
{
  HOPLOP = 0,
  HOP5 = 1,
  HOP4 = 2,
  LOP3 = 3,
  LOP1 = 4,
  EE248 = 5,
  UNDEFINED = 6
};
#endif
#define MAP_CHROMA(c) (ComponentID(c))

enum InputColourSpaceConversion // defined in terms of conversion prior to input of encoder.
{
  IPCOLOURSPACE_UNCHANGED               = 0,
  IPCOLOURSPACE_YCbCrtoYCrCb            = 1, // Mainly used for debug!
  IPCOLOURSPACE_YCbCrtoYYY              = 2, // Mainly used for debug!
  IPCOLOURSPACE_RGBtoGBR                = 3,
  NUMBER_INPUT_COLOUR_SPACE_CONVERSIONS = 4
};

enum MATRIX_COEFFICIENTS // Table E.5 (Matrix coefficients)
{
  MATRIX_COEFFICIENTS_RGB                           = 0,
  MATRIX_COEFFICIENTS_BT709                         = 1,
  MATRIX_COEFFICIENTS_UNSPECIFIED                   = 2,
  MATRIX_COEFFICIENTS_RESERVED_BY_ITUISOIEC         = 3,
  MATRIX_COEFFICIENTS_USFCCT47                      = 4,
  MATRIX_COEFFICIENTS_BT601_625                     = 5,
  MATRIX_COEFFICIENTS_BT601_525                     = 6,
  MATRIX_COEFFICIENTS_SMPTE240                      = 7,
  MATRIX_COEFFICIENTS_YCGCO                         = 8,
  MATRIX_COEFFICIENTS_BT2020_NON_CONSTANT_LUMINANCE = 9,
  MATRIX_COEFFICIENTS_BT2020_CONSTANT_LUMINANCE     = 10,
};

/// supported prediction type
enum PredMode
{
  MODE_INTER                 = 0,     ///< inter-prediction mode
  MODE_INTRA                 = 1,     ///< intra-prediction mode
  MODE_IBC                   = 2,     ///< ibc-prediction mode
  MODE_PLT                   = 3,     ///< plt-prediction mode
  NUMBER_OF_PREDICTION_MODES = 4,
};

/// reference list index
enum RefPicList
{
  REF_PIC_LIST_0               = 0,   ///< reference list 0
  REF_PIC_LIST_1               = 1,   ///< reference list 1
  NUM_REF_PIC_LIST_01          = 2,
  REF_PIC_LIST_X               = 100  ///< special mark
};

#define L0 REF_PIC_LIST_0
#define L1 REF_PIC_LIST_1

#if GPM_EXTENSION || JVET_AC0112_IBC_GPM || SGPM
enum GeoTmMvCand
{
  GEO_TM_OFF                   = 0,
  GEO_TM_SHAPE_AL              = 1,
  GEO_TM_SHAPE_A               = 2,
  GEO_TM_SHAPE_L               = 3,
  GEO_NUM_TM_MV_CAND           = 4
};
#endif

/// distortion function index
enum class DFunc
{
  // SSE functions by size
  SSE = 0,
  SSE2,
  SSE4,
  SSE8,
  SSE16,
  SSE32,
  SSE64,
  SSE16N,

  // SAD functions by size
  SAD,
  SAD2,
  SAD4,
  SAD8,
  SAD16,
  SAD32,
  SAD64,
  SAD16N,

  // HAD functions by size
  HAD,
  HAD2,
  HAD4,
  HAD8,
  HAD16,
  HAD32,
  HAD64,
  HAD16N,

  // SAD functions by size (odd sizes)
  SAD12,
  SAD24,
  SAD48,

  // Mean-removed versions
  // NOTE: order must be the same as the regular versions above

  MRSAD,
  MRSAD2,
  MRSAD4,
  MRSAD8,
  MRSAD16,
  MRSAD32,
  MRSAD64,
  MRSAD16N,

  MRHAD,
  MRHAD2,
  MRHAD4,
  MRHAD8,
  MRHAD16,
  MRHAD32,
  MRHAD64,
  MRHAD16N,

  MRSAD12,
  MRSAD24,
  MRSAD48,

  // Full precision versions of SAD functions
  SAD_FULL_NBIT,
  SAD_FULL_NBIT2,
  SAD_FULL_NBIT4,
  SAD_FULL_NBIT8,
  SAD_FULL_NBIT16,
  SAD_FULL_NBIT32,
  SAD_FULL_NBIT64,
  SAD_FULL_NBIT16N,

  SAD_INTERMEDIATE_BITDEPTH,

  SAD_WITH_MASK,
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
  TM_A_WSAD_FULL_NBIT,
  TM_L_WSAD_FULL_NBIT,
  TM_A_WMRSAD_FULL_NBIT,
  TM_L_WMRSAD_FULL_NBIT,
#endif

  NUM
};

enum class DFuncDiff;

static inline DFuncDiff operator-(const DFunc &a, const DFunc &b)
{
  return static_cast<DFuncDiff>(to_underlying(a) - to_underlying(b));
}
static inline DFunc operator+(const DFunc &a, const DFuncDiff &b)
{
  return static_cast<DFunc>(to_underlying(a) + to_underlying(b));
}
#if WCG_EXT
enum class DFuncWtd
{
  // Weighted SSE functions by size
  SSE_WTD,
  SSE2_WTD,
  SSE4_WTD,
  SSE8_WTD,
  SSE16_WTD,
  SSE32_WTD,
  SSE64_WTD,
  SSE16N_WTD,

  NUM
};
static inline DFuncWtd operator+(const DFuncWtd &a, const DFuncDiff &b)
{
  return static_cast<DFuncWtd>(to_underlying(a) + to_underlying(b));
}
#endif

/// motion vector predictor direction used in AMVP
enum MvpDir
{
  MD_LEFT = 0,          ///< MVP of left block
  MD_ABOVE,             ///< MVP of above block
  MD_ABOVE_RIGHT,       ///< MVP of above right block
  MD_BELOW_LEFT,        ///< MVP of below left block
  MD_ABOVE_LEFT         ///< MVP of above left block
};

enum TransformDirection
{
  TRANSFORM_FORWARD              = 0,
  TRANSFORM_INVERSE              = 1,
  TRANSFORM_NUMBER_OF_DIRECTIONS = 2
};

/// supported ME search methods
enum class MESearchMethod : int
{
  FULL = 0,
  DIAMOND,
  SELECTIVE,
  DIAMOND_ENHANCED,
  NUM
};

/// coefficient scanning type used in ACS
enum class CoeffScanType
{
  DIAG = 0,
  TRAV_HOR = 1,
  TRAV_VER = 2,
  NUM
};

static inline CoeffScanType operator++(CoeffScanType &a, int)
{
  CoeffScanType b = a;
  a = static_cast<CoeffScanType>(to_underlying(a) + 1);
  return b;
}

enum CoeffScanGroupType
{
  SCAN_UNGROUPED   = 0,
  SCAN_GROUPED_4x4 = 1,
  SCAN_NUMBER_OF_GROUP_TYPES = 2
};

enum ScalingListMode
{
  SCALING_LIST_OFF,
  SCALING_LIST_DEFAULT,
  SCALING_LIST_FILE_READ
};

enum ScalingListSize
{
  SCALING_LIST_1x1 = 0,
  SCALING_LIST_2x2,
  SCALING_LIST_4x4,
  SCALING_LIST_8x8,
  SCALING_LIST_16x16,
  SCALING_LIST_32x32,
  SCALING_LIST_64x64,
  SCALING_LIST_128x128,
  SCALING_LIST_SIZE_NUM,
  //for user define matrix
  SCALING_LIST_FIRST_CODED = SCALING_LIST_2x2,
  SCALING_LIST_LAST_CODED = SCALING_LIST_64x64
};

enum ScalingList1dStartIdx
{
  SCALING_LIST_1D_START_2x2    = 0,
  SCALING_LIST_1D_START_4x4    = 2,
  SCALING_LIST_1D_START_8x8    = 8,
  SCALING_LIST_1D_START_16x16  = 14,
  SCALING_LIST_1D_START_32x32  = 20,
  SCALING_LIST_1D_START_64x64  = 26,
};

// For use with decoded picture hash SEI messages, generated by encoder.
enum class HashType
{
  NONE     = -1,
  MD5      = 0,
  CRC      = 1,
  CHECKSUM = 2,
  NUM
};

enum class SAOMode : uint8_t
{
  OFF = 0,
  NEW,
  MERGE,
  NUM
};

enum class SAOModeMergeTypes : int8_t
{
  NONE = -1,
  LEFT = 0,
  ABOVE,
  NUM
};

enum class SAOModeNewTypes : int8_t
{
  NONE     = -1,
  START_EO = 0,
  EO_0     = START_EO,
  EO_90,
  EO_135,
  EO_45,

  START_BO,
  BO = START_BO,

  NUM
};

inline SAOModeNewTypes operator+(SAOModeNewTypes i, int j) { return static_cast<SAOModeNewTypes>(to_underlying(i) + j); }
inline int      operator-(SAOModeNewTypes i, SAOModeNewTypes j) { return to_underlying(i) - to_underlying(j); }

static constexpr int NUM_SAO_EO_TYPES_LOG2 = 2;

enum SAOEOClasses
{
  SAO_CLASS_EO_FULL_VALLEY = 0,
  SAO_CLASS_EO_HALF_VALLEY = 1,
  SAO_CLASS_EO_PLAIN       = 2,
  SAO_CLASS_EO_HALF_PEAK   = 3,
  SAO_CLASS_EO_FULL_PEAK   = 4,
  NUM_SAO_EO_CLASSES,
};

enum EOI_OptimizationType
{
  UNDEFINED = 0,
  OBJECT_BASED_OPTIMIZATION = 1,
  TEMPORAL_RESAMPLING = 2,
  SPATIAL_RESAMPLING = 4,
  TEMPORAL_QUALITY_OPTIMIZATION = 8,
  SPATIAL_QUALITY_OPTIMIZATION = 16,
  PRIVACY_PROTECTION_OPTIMIZATION = 32,
};

enum EOI_PRIVACY_PROTECTION
{
  BLURRING = 1,
  REPLACING = 2,
  MASKING = 4,
  PIXELATION = 8
};

enum EOI_OBJECT_BASED
{
  BLURRED = 1,
  COARSER_QUANTIZATION = 2,
  OVERWRITTEN_CONSTANT = 4,
  OVERWRITTEN_NONCONSTANT = 8,
  SIZE_BASED = 16
};

enum NNPC_PaddingType
{
  ZERO_PADDING = 0,
  REPLICATION_PADDING = 1,
  REFLECTION_PADDING = 2,
  WRAP_AROUND_PADDING = 3,
  FIXED_PADDING = 4
};

enum NNPC_PurposeType
{
  UNKONWN                    = 0,
  VISUAL_QUALITY_IMPROVEMENT = 1,
  CHROMA_UPSAMPLING          = 2,
  RESOLUTION_UPSAMPLING      = 4,
  FRAME_RATE_UPSAMPLING      = 8,
  BIT_DEPTH_UPSAMPLING       = 16,
  COLOURIZATION              = 32,
  TEMPORAL_EXTRAPOLATION     = 64,
  SPATIAL_EXTRAPOLATION      = 128
};

enum POST_FILTER_MODE
{
  ISO_IEC_15938_17 = 0,
  URI = 1
};

struct Fraction
{
  int num = 0;
  int den = 1;

  int    getIntValRound() const { return (num + den / 2) / den; }
  double getFloatVal() const { return static_cast<double>(num) / den; }
};

inline bool operator==(const Fraction& a, const Fraction& b) { return a.num == b.num && a.den == b.den; }
inline bool operator!=(const Fraction& a, const Fraction& b) { return !(a == b); }

#define NUM_SAO_BO_CLASSES_LOG2  5
#define NUM_SAO_BO_CLASSES       (1<<NUM_SAO_BO_CLASSES_LOG2)

#if CCSAO
enum CCSAOSetTypes
{
  CCSAO_SET_TYPE_BAND = 0,
  CCSAO_SET_TYPE_EDGE = 1,
  NUM_CCSAO_SET_TYPES = 2
};
enum CCSAOReuseModes
{
  CCSAO_DONT_REUSE = 0,
  CCSAO_REUSE_PARAM = 1,
  CCSAO_REUSE_PARAM_CTU = 2,
  NUM_CCSAO_REUSE_MODES = 3
};
#endif

namespace Profile
{
  enum Name
  {
    NONE                                 = 0,
    INTRA                                = 8,
    STILL_PICTURE                        = 64,
    MAIN_10                              = 1,
    MAIN_10_STILL_PICTURE                = MAIN_10 | STILL_PICTURE,
    MULTILAYER_MAIN_10                   = 17,
    MULTILAYER_MAIN_10_STILL_PICTURE     = MULTILAYER_MAIN_10 | STILL_PICTURE,
    MAIN_10_444                          = 33,
    MAIN_10_444_STILL_PICTURE            = MAIN_10_444 | STILL_PICTURE,
    MULTILAYER_MAIN_10_444               = 49,
    MULTILAYER_MAIN_10_444_STILL_PICTURE = MULTILAYER_MAIN_10_444 | STILL_PICTURE,
    MAIN_12                              = 2,
    MAIN_12_444                          = 34,
    MAIN_16_444                          = 35,
    MAIN_12_INTRA                        = MAIN_12 | INTRA,
    MAIN_12_444_INTRA                    = MAIN_12_444 | INTRA,
    MAIN_16_444_INTRA                    = MAIN_16_444 | INTRA,
    MAIN_12_STILL_PICTURE                = MAIN_12 | STILL_PICTURE,
    MAIN_12_444_STILL_PICTURE            = MAIN_12_444 | STILL_PICTURE,
    MAIN_16_444_STILL_PICTURE            = MAIN_16_444 | STILL_PICTURE,
  };
}

namespace Level
{
  enum Tier
  {
    MAIN = 0,
    HIGH = 1,
    NUMBER_OF_TIERS=2
  };

  enum Name
  {
    // code = (major_level * 16 + minor_level * 3)
    NONE     = 0,
    LEVEL1   = 16,
    LEVEL2   = 32,
    LEVEL2_1 = 35,
    LEVEL3   = 48,
    LEVEL3_1 = 51,
    LEVEL4   = 64,
    LEVEL4_1 = 67,
    LEVEL5   = 80,
    LEVEL5_1 = 83,
    LEVEL5_2 = 86,
    LEVEL6   = 96,
    LEVEL6_1 = 99,
    LEVEL6_2 = 102,
    LEVEL6_3 = 105,
    LEVEL15_5 = 255,
  };
}

enum CostMode
{
  COST_STANDARD_LOSSY              = 0,
  COST_SEQUENCE_LEVEL_LOSSLESS     = 1,
  COST_LOSSLESS_CODING             = 2,
  COST_MIXED_LOSSLESS_LOSSY_CODING = 3
};

enum WeightedPredictionMethod
{
  WP_PER_PICTURE_WITH_SIMPLE_DC_COMBINED_COMPONENT                          =0,
  WP_PER_PICTURE_WITH_SIMPLE_DC_PER_COMPONENT                               =1,
  WP_PER_PICTURE_WITH_HISTOGRAM_AND_PER_COMPONENT                           =2,
  WP_PER_PICTURE_WITH_HISTOGRAM_AND_PER_COMPONENT_AND_CLIPPING              =3,
  WP_PER_PICTURE_WITH_HISTOGRAM_AND_PER_COMPONENT_AND_CLIPPING_AND_EXTENSION=4
};

enum FastInterSearchMode
{
  FASTINTERSEARCH_DISABLED = 0,
  FASTINTERSEARCH_MODE1    = 1, // TODO: assign better names to these.
  FASTINTERSEARCH_MODE2    = 2,
  FASTINTERSEARCH_MODE3    = 3
};

enum SPSExtensionFlagIndex
{
  SPS_EXT__REXT           = 0,
  NUM_SPS_EXTENSION_FLAGS = 8
};

// TODO: Existing names used for the different NAL unit types can be altered to better reflect the names in the spec.
//       However, the names in the spec are not yet stable at this point. Once the names are stable, a cleanup
//       effort can be done without use of macros to alter the names used to indicate the different NAL unit types.
enum NalUnitType
{
  NAL_UNIT_CODED_SLICE_TRAIL = 0,   // 0
  NAL_UNIT_CODED_SLICE_STSA,        // 1
  NAL_UNIT_CODED_SLICE_RADL,        // 2
  NAL_UNIT_CODED_SLICE_RASL,        // 3

  NAL_UNIT_RESERVED_VCL_4,
  NAL_UNIT_RESERVED_VCL_5,
  NAL_UNIT_RESERVED_VCL_6,

  NAL_UNIT_CODED_SLICE_IDR_W_RADL,  // 7
  NAL_UNIT_CODED_SLICE_IDR_N_LP,    // 8
  NAL_UNIT_CODED_SLICE_CRA,         // 9
  NAL_UNIT_CODED_SLICE_GDR,         // 10

  NAL_UNIT_RESERVED_IRAP_VCL_11,
  NAL_UNIT_OPI,                     // 12
  NAL_UNIT_DCI,                     // 13
  NAL_UNIT_VPS,                     // 14
  NAL_UNIT_SPS,                     // 15
  NAL_UNIT_PPS,                     // 16
  NAL_UNIT_PREFIX_APS,              // 17
  NAL_UNIT_SUFFIX_APS,              // 18
  NAL_UNIT_PH,                      // 19
  NAL_UNIT_ACCESS_UNIT_DELIMITER,   // 20
  NAL_UNIT_EOS,                     // 21
  NAL_UNIT_EOB,                     // 22
  NAL_UNIT_PREFIX_SEI,              // 23
  NAL_UNIT_SUFFIX_SEI,              // 24
  NAL_UNIT_FD,                      // 25

  NAL_UNIT_RESERVED_NVCL_26,
  NAL_UNIT_RESERVED_NVCL_27,

  NAL_UNIT_UNSPECIFIED_28,
  NAL_UNIT_UNSPECIFIED_29,
  NAL_UNIT_UNSPECIFIED_30,
  NAL_UNIT_UNSPECIFIED_31,
  NAL_UNIT_INVALID
};


#if SHARP_LUMA_DELTA_QP
enum LumaLevelToDQPMode
{
  LUMALVL_TO_DQP_DISABLED   = 0,
  LUMALVL_TO_DQP_AVG_METHOD = 1, // use average of CTU to determine luma level
  LUMALVL_TO_DQP_NUM_MODES  = 2
};
#endif

enum class MergeType : uint8_t
{
  DEFAULT_N = 0,
  SUBPU_ATMVP,
  IBC,
  NUM
};

static constexpr int MAX_NUM_APS(ApsType t)
{
  switch (t)
  {
#if JVET_AK0065_TALF  
  case ApsType::TALF:
#endif
  case ApsType::ALF:
  case ApsType::SCALING_LIST:
    return 8;
  case ApsType::LMCS:
    return 4;
  default:
    return 32;
  }
}

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
static constexpr int ALF_NUM_FIXED_FILTER_SETS       = 2;
#else
static constexpr int ALF_NUM_FIXED_FILTER_SETS       = 16;
#endif
static constexpr int ALF_CTB_MAX_NUM_APS             = MAX_NUM_APS(ApsType::ALF);
static constexpr int ALF_MAX_NUM_ALTERNATIVES_CHROMA = 8;

#if ALF_LUMA_ALTERNATIVE
static constexpr int ALF_MAX_NUM_ALTERNATIVES_LUMA   = 4;
#else
static constexpr int ALF_MAX_NUM_ALTERNATIVES_LUMA   = 1;
#endif

#if JVET_AK0065_TALF
static constexpr int TALF_CTB_MAX_NUM_APS = MAX_NUM_APS(ApsType::TALF);
static constexpr int TALF_ALF_CTB_MAX_NUM_APS = std::max(TALF_CTB_MAX_NUM_APS, ALF_CTB_MAX_NUM_APS);
enum class TAlfMode : int8_t
{
  FORWARD_TALF_MV  = 0,
  BACKWARD_TALF_MV = 1,
  BIDIR_TALF_MV    = 2,
  FORWARD_TALF     = 3,
  BACKWARD_TALF    = 4,
  BIDIR_TALF       = 5,
  NUM_TALF_MODE
};
inline bool isBiTalf(TAlfMode tAlfMode)   { return tAlfMode == TAlfMode::BIDIR_TALF || tAlfMode == TAlfMode::BIDIR_TALF_MV; }
inline bool isMvTAlf(TAlfMode tAlfMode)   { return tAlfMode  < TAlfMode::FORWARD_TALF; }
inline bool isFwdTAlf(TAlfMode tAlfMode)  { return tAlfMode == TAlfMode::FORWARD_TALF || tAlfMode == TAlfMode::FORWARD_TALF_MV; }
inline TAlfMode operator+(TAlfMode i, TAlfMode j) { return static_cast<TAlfMode>(to_underlying(i) + to_underlying(j)); }
inline TAlfMode operator+(TAlfMode i, int j) { return static_cast<TAlfMode>(to_underlying(i) + j); }
inline int      operator-(TAlfMode i, TAlfMode j) { return to_underlying(i) - to_underlying(j); }
#endif

enum class AlfMode : int8_t
{
  OFF         = -1,
  LUMA_FIXED0 = 0,
  LUMA0       = LUMA_FIXED0 + ALF_NUM_FIXED_FILTER_SETS,
#if ALF_IMPROVEMENT
  CHROMA0     = LUMA0 + ALF_CTB_MAX_NUM_APS * ALF_MAX_NUM_ALTERNATIVES_LUMA,
#else
  CHROMA0     = LUMA0 + ALF_CTB_MAX_NUM_APS,
#endif
  NUM         = CHROMA0 + ALF_MAX_NUM_ALTERNATIVES_CHROMA
};

inline AlfMode operator+(AlfMode i, int j) { return static_cast<AlfMode>(to_underlying(i) + j); }
inline int     operator-(AlfMode i, AlfMode j) { return to_underlying(i) - to_underlying(j); }

inline bool isAlfLumaFixed(AlfMode m) { return m >= AlfMode::LUMA_FIXED0 && m < AlfMode::LUMA0; }
#if ALF_IMPROVEMENT
inline bool isAlfLumaOnline(AlfMode m) { return m >= AlfMode::LUMA0 && m < AlfMode::CHROMA0; }
inline int8_t alfLumaApsIdx(AlfMode m) { return (m - AlfMode::LUMA0) / ALF_MAX_NUM_ALTERNATIVES_LUMA; }
inline int8_t alfLumaAltIdx(AlfMode m) {return (m - AlfMode::LUMA0) % ALF_MAX_NUM_ALTERNATIVES_LUMA; }
inline AlfMode getAlfLumaMode(int filterSetIdx, int altIdx) {return static_cast<AlfMode>(filterSetIdx < ALF_NUM_FIXED_FILTER_SETS ? filterSetIdx : ALF_NUM_FIXED_FILTER_SETS + (filterSetIdx - ALF_NUM_FIXED_FILTER_SETS) * ALF_MAX_NUM_ALTERNATIVES_LUMA + altIdx);}
#endif

using AlfCoeff = int16_t;
using AlfBankIdx = uint8_t;
using AlfClipIdx = uint8_t;

//////////////////////////////////////////////////////////////////////////
// Encoder modes to try out
//////////////////////////////////////////////////////////////////////////

enum EncModeFeature
{
  ENC_FT_FRAC_BITS = 0,
  ENC_FT_DISTORTION,
  ENC_FT_RD_COST,
  ENC_FT_ENC_MODE_TYPE,
  ENC_FT_ENC_MODE_OPTS,
  ENC_FT_ENC_MODE_PART,
  NUM_ENC_FEATURES
};

#if INTRA_CHROMA_CCCM
enum CccmModes
{
  CCCM_NORMAL_MODE      = 0,
  CCCM_MDF1_MODE        = 1,
  CCCM_MDF2_MODE        = 2,
  CCCM_MDF3_MODE        = 3,
  CCCM_NOSUB_MODE       = 4,
};
#endif

enum ImvMode
{
  IMV_OFF = 0,
  IMV_FPEL,
  IMV_4PEL,
  IMV_HPEL,
  NUM_IMV_MODES
};


// ====================================================================================================================
// Type definition
// ====================================================================================================================

/// parameters for adaptive loop filter

#define MAX_NUM_SAO_CLASSES  32  //(NUM_SAO_EO_GROUPS > NUM_SAO_BO_GROUPS)?NUM_SAO_EO_GROUPS:NUM_SAO_BO_GROUPS

struct SAOOffset
{
  SAOMode modeIdc; // NEW, MERGE, OFF
  union
  {
    SAOModeMergeTypes mergeType;
    SAOModeNewTypes   newType;
  } typeIdc;
  int typeAuxInfo; // BO: starting band index
  int offset[MAX_NUM_SAO_CLASSES];

  SAOOffset();
  ~SAOOffset();
  void reset();

  const SAOOffset& operator= (const SAOOffset& src);
};

struct SAOBlkParam
{

  SAOBlkParam();
  ~SAOBlkParam();
  void reset();
  const SAOBlkParam& operator= (const SAOBlkParam& src);
  SAOOffset& operator[](int compIdx){ return offsetParam[compIdx];}
  const SAOOffset& operator[](int compIdx) const { return offsetParam[compIdx];}
private:
  SAOOffset offsetParam[MAX_NUM_COMPONENT];

};

#if JVET_V0094_AF0112_BILATERAL_FILTER
class BifParams
{
public:
  int              frmOn;      // slice_bif_enabled_flag
  int              allCtuOn;   // slice_bif_all_ctb_enabled_flag
  int              numBlocks;
  std::vector<int> ctuOn;   // bif_ctb_flag[][]
};
#endif

#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
struct CclmModel
{
  // First model
  int a        = 0;
  int b        = 0;
  int shift    = 0;
  int midLuma  = 0;

#if MMLM
  // Second model
  int a2       = 0;
  int b2       = 0;
  int shift2   = 0;
  int midLuma2 = 0;
  int yThres   = 0;
#endif

  void setFirstModel (int xa, int xb, int xshift)           { a  = xa; b  = xb; shift  = xshift; }
#if MMLM
  void setSecondModel(int xa, int xb, int xshift, int xthr) { a2 = xa; b2 = xb; shift2 = xshift; yThres = xthr; }
#endif
};
#endif

using BitDepths = EnumArray<int, ChannelType>;

struct ScalingRatio
{
  static constexpr int BITS = 14;

  int x;
  int y;

  bool operator==(const ScalingRatio &s) const { return x == s.x && y == s.y; }
  bool operator!=(const ScalingRatio &s) const { return x != s.x || y != s.y; }
};

enum class PLTRunMode : uint8_t
{
  INDEX = 0,
  COPY,
  NUM
};

struct LutModel
{
  bool             presentFlag = false;
  int              numLutValues = 0;
  std::vector<Pel> lutValues;
};

struct PictureHash
{
  std::vector<uint8_t> hash;

  bool operator==(const PictureHash &other) const
  {
    if (other.hash.size() != hash.size())
    {
      return false;
    }
    for(uint32_t i=0; i<uint32_t(hash.size()); i++)
    {
      if (other.hash[i] != hash[i])
      {
        return false;
      }
    }
    return true;
  }

  bool operator!=(const PictureHash &other) const
  {
    return !(*this == other);
  }
};

struct SEITimeSet
{
  SEITimeSet() : clockTimeStampFlag(false),
                     numUnitFieldBasedFlag(false),
                     countingType(0),
                     fullTimeStampFlag(false),
                     discontinuityFlag(false),
                     cntDroppedFlag(false),
                     numberOfFrames(0),
                     secondsValue(0),
                     minutesValue(0),
                     hoursValue(0),
                     secondsFlag(false),
                     minutesFlag(false),
                     hoursFlag(false),
                     timeOffsetLength(0),
                     timeOffsetValue(0)
  { }
  bool clockTimeStampFlag;
  bool numUnitFieldBasedFlag;
  int  countingType;
  bool fullTimeStampFlag;
  bool discontinuityFlag;
  bool cntDroppedFlag;
  int  numberOfFrames;
  int  secondsValue;
  int  minutesValue;
  int  hoursValue;
  bool secondsFlag;
  bool minutesFlag;
  bool hoursFlag;
  int  timeOffsetLength;
  int  timeOffsetValue;
};

struct SEIMasteringDisplay
{
  bool      colourVolumeSEIEnabled;
  uint32_t      maxLuminance;
  uint32_t      minLuminance;
  uint16_t    primaries[3][2];
  uint16_t    whitePoint[2];
};

struct SEIQualityMetrics
{
  double psnr = 0;
  double ssim = 0;
  double wpsnr = 0;
  double wspsnr = 0;
};

struct SEIComplexityMetrics
{
  uint32_t portionNonZeroBlocksArea = 0;
  uint32_t portionNonZero_4_8_16BlocksArea = 0;
  uint32_t portionNonZero_32_64_128BlocksArea = 0;
  uint32_t portionNonZero_256_512_1024BlocksArea = 0;
  uint32_t portionNonZero_2048_4096BlocksArea = 0;
  uint32_t portionNonZeroTransformCoefficientsArea = 0;
  uint32_t portionIntraPredictedBlocksArea = 0;
  uint32_t portionBdofBlocksArea = 0;
  uint32_t portionBiAndGpmPredictedBlocksArea = 0;
  uint32_t portionDeblockingInstances = 0;
  uint32_t portionSaoInstances = 0;
  uint32_t portionAlfInstances = 0;
};


#if SHARP_LUMA_DELTA_QP
struct LumaLevelToDeltaQPMapping
{
  LumaLevelToDQPMode                 mode;             ///< use deltaQP determined by block luma level
  double                             maxMethodWeight;  ///< weight of max luma value when mode = 2
  std::vector< std::pair<int, int> > mapping;          ///< first=luma level, second=delta QP.
#if ENABLE_QPA
  bool isEnabled() const { return (mode != LUMALVL_TO_DQP_DISABLED && mode != LUMALVL_TO_DQP_NUM_MODES); }
#else
  bool isEnabled() const { return mode!=LUMALVL_TO_DQP_DISABLED; }
#endif
};
#endif

#if ER_CHROMA_QP_WCG_PPS
struct WCGChromaQPControl
{
  bool isEnabled() const { return enabled; }
  bool   enabled;         ///< Enabled flag (0:default)
  double chromaCbQpScale; ///< Chroma Cb QP Scale (1.0:default)
  double chromaCrQpScale; ///< Chroma Cr QP Scale (1.0:default)
  double chromaQpScale;   ///< Chroma QP Scale (0.0:default)
  double chromaQpOffset;  ///< Chroma QP Offset (0.0:default)
};
#endif

class ChromaCbfs
{
public:
  ChromaCbfs()
    : Cb(true), Cr(true)
  {}
  ChromaCbfs( bool _cbf )
    : Cb( _cbf ), Cr( _cbf )
  {}
public:
  bool sigChroma( ChromaFormat chromaFormat ) const
  {
    if (chromaFormat == ChromaFormat::_400)
    {
      return false;
    }
    return   ( Cb || Cr );
  }
  bool& cbf( ComponentID compID )
  {
    bool *cbfs[MAX_NUM_TBLOCKS] = { nullptr, &Cb, &Cr };

    return *cbfs[compID];
  }
public:
  bool Cb;
  bool Cr;
};


enum MsgLevel
{
  SILENT  = 0,
  ERROR   = 1,
  WARNING = 2,
  INFO    = 3,
  NOTICE  = 4,
  VERBOSE = 5,
  DETAILS = 6
};
enum RESHAPE_SIGNAL_TYPE
{
  RESHAPE_SIGNAL_SDR = 0,
  RESHAPE_SIGNAL_PQ  = 1,
  RESHAPE_SIGNAL_HLG = 2,
  RESHAPE_SIGNAL_NULL = 100,
};

#if EIP
enum EIP_REFERENCE_TYPE
{
  EIP_A = 0,
  EIP_AL = 1,
  EIP_L = 2,
  EIP_AL_A = 3,
  EIP_AL_L = 4,
  EIP_A_L = 5,
  EIP_AL_A_L = 6,
  NUM_EIP_TPL_TYPE = 7,
};

enum EIP_FILTER_TYPE
{
  EIP_FILTER_S  = 0,
  EIP_FILTER_V  = 1,
  EIP_FILTER_H  = 2,
  NUM_EIP_SHAPE = 3,
};

struct EIPInfo
{
  int recoType;
  int filterShape;

  EIPInfo() : recoType(0), filterShape(0) {}
  EIPInfo(int _recoType, int _filterShape) : recoType(_recoType), filterShape(_filterShape) {}
};
#endif

enum EncType
{
  ENC_PRE = 0,
  ENC_FULL = 1,
};

// ---------------------------------------------------------------------------
// exception class
// ---------------------------------------------------------------------------

class Exception : public std::exception
{
public:
  Exception( const std::string& _s ) : m_str( _s ) { }
  Exception( const Exception& _e ) : std::exception( _e ), m_str( _e.m_str ) { }
  virtual ~Exception() noexcept { };
  virtual const char* what() const noexcept { return m_str.c_str(); }
  Exception& operator=( const Exception& _e ) { std::exception::operator=( _e ); m_str = _e.m_str; return *this; }
  template<typename T> Exception& operator<<( T t ) { std::ostringstream oss; oss << t; m_str += oss.str(); return *this; }
private:
  std::string m_str;
};

// if a check fails with THROW or CHECK, please check if ported correctly from assert in revision 1196)
#define THROW(x)            throw( Exception( "\nERROR: In function \"" ) << __FUNCTION__ << "\" in " << __FILE__ << ":" << __LINE__ << ": " << x )
#define CHECK(c,x)          if(c){ THROW(x); }
#define EXIT(x)             throw( Exception( "\n" ) << x << "\n" )
#define CHECK_NULLPTR(_ptr) CHECK( !( _ptr ), "Accessing an empty pointer pointer!" )

#if !NDEBUG  // for non MSVC compiler, define _DEBUG if in debug mode to have same behavior between MSVC and others in debug
#ifndef _DEBUG
#define _DEBUG 1
#endif
#endif

#if defined( _DEBUG )
#define CHECKD(c,x)         if(c){ THROW(x); }
#else
#define CHECKD(c,x)
#endif // _DEBUG

// ---------------------------------------------------------------------------
// static vector
// ---------------------------------------------------------------------------

template<typename T, size_t N>
class static_vector
{
  T _arr[ N ];
  size_t _size;

public:

  typedef T         value_type;
  typedef size_t    size_type;
  typedef ptrdiff_t difference_type;
  typedef T&        reference;
  typedef T const&  const_reference;
  typedef T*        pointer;
  typedef T const*  const_pointer;
  typedef T*        iterator;
  typedef T const*  const_iterator;

  static constexpr size_type max_num_elements = N;

  static_vector() : _size( 0 )                                 { }
  static_vector( size_t N_ ) : _size( N_ )                     { }
  static_vector( size_t N_, const T& _val ) : _size( 0 )       { resize( N_, _val ); }
  template<typename It>
  static_vector( It _it1, It _it2 ) : _size( 0 )               { while( _it1 < _it2 ) _arr[ _size++ ] = *_it1++; }
  static_vector( std::initializer_list<T> _il ) : _size( 0 )
  {
    typename std::initializer_list<T>::iterator _src1 = _il.begin();
    typename std::initializer_list<T>::iterator _src2 = _il.end();

    while( _src1 < _src2 ) _arr[ _size++ ] = *_src1++;

    CHECKD( _size > N, "capacity exceeded" );
  }
  static_vector& operator=( std::initializer_list<T> _il )
  {
    _size = 0;

    typename std::initializer_list<T>::iterator _src1 = _il.begin();
    typename std::initializer_list<T>::iterator _src2 = _il.end();

    while( _src1 < _src2 ) _arr[ _size++ ] = *_src1++;

    CHECKD( _size > N, "capacity exceeded" );

    return *this;
  }

  void resize( size_t N_ )                      { CHECKD( N_ > N, "capacity exceeded" ); while(_size < N_) _arr[ _size++ ] = T() ; _size = N_; }
  void resize( size_t N_, const T& _val )       { CHECKD( N_ > N, "capacity exceeded" ); while(_size < N_) _arr[ _size++ ] = _val; _size = N_; }
  void reserve( size_t N_ )                     { CHECKD( N_ > N, "capacity exceeded" ); }
  void push_back( const T& _val )               { CHECKD( _size >= N, "capacity exceeded" ); _arr[ _size++ ] = _val; }
  void push_back( T&& val )                     { CHECKD( _size >= N, "capacity exceeded" ); _arr[ _size++ ] = std::forward<T>( val ); }
  void pop_back()                               { CHECKD( _size == 0, "calling pop_back on an empty vector" ); _size--; }
  void pop_front()                              { CHECKD( _size == 0, "calling pop_front on an empty vector" ); _size--; for( int i = 0; i < _size; i++ ) _arr[i] = _arr[i + 1]; }
  void clear()                                  { _size = 0; }
  reference       at( size_t _i )               { CHECKD( _i >= _size, "Trying to access an out-of-bound-element" ); return _arr[ _i ]; }
  const_reference at( size_t _i ) const         { CHECKD( _i >= _size, "Trying to access an out-of-bound-element" ); return _arr[ _i ]; }
  reference       operator[]( size_t _i )       { CHECKD( _i >= _size, "Trying to access an out-of-bound-element" ); return _arr[ _i ]; }
  const_reference operator[]( size_t _i ) const { CHECKD( _i >= _size, "Trying to access an out-of-bound-element" ); return _arr[ _i ]; }
  reference       front()                       { CHECKD( _size == 0, "Trying to access the first element of an empty vector" ); return _arr[ 0 ]; }
  const_reference front() const                 { CHECKD( _size == 0, "Trying to access the first element of an empty vector" ); return _arr[ 0 ]; }
  reference       back()                        { CHECKD( _size == 0, "Trying to access the last element of an empty vector" );  return _arr[ _size - 1 ]; }
  const_reference back() const                  { CHECKD( _size == 0, "Trying to access the last element of an empty vector" );  return _arr[ _size - 1 ]; }
  pointer         data()                        { return _arr; }
  const_pointer   data() const                  { return _arr; }
  iterator        begin()                       { return _arr; }
  const_iterator  begin() const                 { return _arr; }
  const_iterator  cbegin() const                { return _arr; }
  iterator        end()                         { return _arr + _size; }
  const_iterator  end() const                   { return _arr + _size; };
  const_iterator  cend() const                  { return _arr + _size; };
  size_type       size() const                  { return _size; };
  size_type       byte_size() const             { return _size * sizeof( T ); }
  bool            empty() const                 { return _size == 0; }

  size_type       capacity() const              { return N; }
  size_type       max_size() const              { return N; }
  size_type       byte_capacity() const         { return sizeof(_arr); }

  iterator        insert( const_iterator _pos, const T& _val )
                                                { CHECKD( _size >= N, "capacity exceeded" );
                                                  for( difference_type i = _size - 1; i >= _pos - _arr; i-- ) _arr[i + 1] = _arr[i];
                                                  *const_cast<iterator>( _pos ) = _val;
                                                  _size++;
                                                  return const_cast<iterator>( _pos ); }

  iterator        insert( const_iterator _pos, T&& _val )
                                                { CHECKD( _size >= N, "capacity exceeded" );
                                                  for( difference_type i = _size - 1; i >= _pos - _arr; i-- ) _arr[i + 1] = _arr[i];
                                                  *const_cast<iterator>( _pos ) = std::forward<T>( _val );
                                                  _size++; return const_cast<iterator>( _pos ); }
  template<class InputIt>
  iterator        insert( const_iterator _pos, InputIt first, InputIt last )
                                                { const difference_type numEl = last - first;
                                                  CHECKD( _size + numEl > N, "capacity exceeded" );
                                                  for( difference_type i = _size - 1; i >= _pos - _arr; i-- ) _arr[i + numEl] = _arr[i];
                                                  iterator it = const_cast<iterator>( _pos ); _size += numEl;
                                                  while( first != last ) *it++ = *first++;
                                                  return const_cast<iterator>( _pos ); }

  iterator        insert( const_iterator _pos, size_t numEl, const T& val )
                                                { //const difference_type numEl = last - first;
                                                  CHECKD( _size + numEl > N, "capacity exceeded" );
                                                  for( difference_type i = _size - 1; i >= _pos - _arr; i-- ) _arr[i + numEl] = _arr[i];
                                                  iterator it = const_cast<iterator>( _pos ); _size += numEl;
                                                  for ( int k = 0; k < numEl; k++) *it++ = val;
                                                  return const_cast<iterator>( _pos ); }

  void            erase( const_iterator _pos )  { iterator it   = const_cast<iterator>( _pos ) - 1;
                                                  iterator last = end() - 1;
                                                  while( ++it != last ) *it = *( it + 1 );
                                                  _size--; }
};


// ---------------------------------------------------------------------------
// This class contains a pool of objects that can be used and reused
// while minimizing the amount of required memory allocation and
// deallocation operations.
// ---------------------------------------------------------------------------

template<typename T> class Pool
{
  std::vector<T *> m_items;

public:
  ~Pool() { deleteEntries(); }

  void deleteEntries()
  {
    for (auto &p: m_items)
    {
      delete p;
      p = nullptr;
    }

    m_items.clear();
  }

  T* get()
  {
    T* ret;

    if (!m_items.empty())
    {
      ret = m_items.back();
      m_items.pop_back();
    }
    else
    {
      ret = new T;
    }

    return ret;
  }

  void giveBack(T *el) { m_items.push_back(el); }

  void giveBack(std::vector<T *> &vel)
  {
    m_items.insert(m_items.end(), vel.begin(), vel.end());
    vel.clear();
  }
};

typedef Pool<struct CodingUnit>     CuPool;
typedef Pool<struct PredictionUnit> PuPool;
typedef Pool<struct TransformUnit>  TuPool;

struct XuPool
{
  CuPool cuPool;
  PuPool puPool;
  TuPool tuPool;
};

#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
enum class Template
{
  ABOVE,
  LEFT,
  NUM,
};

class TemplateType
{
public:
  enum Value
  {
    NO_NEIGHBOR         = 0,
    ABOVE_NEIGHBOR      = 0b01,
    LEFT_NEIGHBOR       = 0b10,
    LEFT_ABOVE_NEIGHBOR = LEFT_NEIGHBOR | ABOVE_NEIGHBOR
  };

private:
  Value m_value;

public:
  constexpr TemplateType(Value value) : m_value(value) {}
  constexpr operator Value() const { return m_value; }

  constexpr bool has(Template t) {
    switch (t)
    {
      case Template::ABOVE: return m_value & ABOVE_NEIGHBOR;
      case Template::LEFT:  return m_value & LEFT_NEIGHBOR;
      default: THROW("Unknown template type " << static_cast<int>(t));
    }
  }
};
#endif

//! \}

#endif


