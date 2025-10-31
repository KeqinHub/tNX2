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

/** \file     CommonDef.h
    \brief    Defines version information, constants and small in-line functions
*/

#ifndef __COMMONDEF__
#define __COMMONDEF__

#include <algorithm>
#include <iostream>
#include <iomanip>
#include <limits>
#include <cstdlib>
#include <cstdint>

#if GREEN_METADATA_SEI_ENABLED
#include <fstream>
#endif

#ifdef _MSC_VER
#if _MSC_VER < 1910
#error "MS Visual Studio version not supported. Please upgrade to Visual Studio 2017 or higher (or use other compilers)"
#endif

#include <intrin.h>

// disable "signed and unsigned mismatch"
#pragma warning( disable : 4018 )
// disable bool coercion "performance warning"
#pragma warning( disable : 4800 )
#endif

#include "CommonSimdCfg.h"
#include "TypeDef.h"
#include "version.h"

//! \ingroup CommonLib
//! \{

// ====================================================================================================================
// Platform information
// ====================================================================================================================

#ifdef __clang__
#define NVM_COMPILEDBY  "[clang %d.%d.%d]", __clang_major__, __clang_minor__, __clang_patchlevel__
#ifdef __IA64__
#define NVM_ONARCH    "[on 64-bit] "
#else
#define NVM_ONARCH    "[on 32-bit] "
#endif
#elif __GNUC__
#define NVM_COMPILEDBY  "[GCC %d.%d.%d]", __GNUC__, __GNUC_MINOR__, __GNUC_PATCHLEVEL__
#ifdef __IA64__
#define NVM_ONARCH    "[on 64-bit] "
#else
#define NVM_ONARCH    "[on 32-bit] "
#endif
#endif

#ifdef __INTEL_COMPILER
#define NVM_COMPILEDBY  "[ICC %d]", __INTEL_COMPILER
#elif defined _MSC_VER
#define NVM_COMPILEDBY  "[VS %d]", _MSC_VER
#endif

#ifndef NVM_COMPILEDBY
#define NVM_COMPILEDBY "[Unk-CXX]"
#endif

#ifdef _WIN32
#define NVM_ONOS        "[Windows]"
#elif  __linux
#define NVM_ONOS        "[Linux]"
#elif  __CYGWIN__
#define NVM_ONOS        "[Cygwin]"
#elif __APPLE__
#define NVM_ONOS        "[Mac OS X]"
#else
#define NVM_ONOS "[Unk-OS]"
#endif

#define NVM_BITS          "[%d bit] ", (sizeof(void*) == 8 ? 64 : 32) ///< used for checking 64-bit O/S

#if JVET_AG0100_TRANSFORM_COEFFICIENT_CODING
#define GTN                                               7
#define GTN_LEVEL                                         (GTN + 1)
#define GTN_MAXSUM                                        80
#define NSIGCTX                                           6
#define NGTXCTX                                           7
#endif

#if JVET_AL0160_SBSMVP
enum SubSmvpType
{
  SUB_SMVP_TYPE_L  =  0,
  SUB_SMVP_TYPE_T  =  1,
  SUB_SMVP_TYPE_TL =  2,
  SUB_SMVP_TYPE_BL =  3,
  SUB_SMVP_TYPE_TR =  4,
  NUM_SUB_SMVP
};
#endif

enum class AffineModel : uint8_t
{
  _4_PARAMS,
  _6_PARAMS,
  NUM
};

static constexpr int    AFFINE_ME_LIST_SIZE    =                        4;
static constexpr int    AFFINE_ME_LIST_SIZE_LD =                        3;
static constexpr double AFFINE_ME_LIST_MVP_TH  =                        1.0;
static constexpr int    AFFINE_MAX_NUM_CP      = 3;   // maximum number of control points for affine

#if JVET_V0094_AF0112_BILATERAL_FILTER
static const int32_t NUMBER_PADDED_SAMPLES = 2;
static const int32_t BIF_ROUND_ADD         = 32;
static const int32_t BIF_ROUND_SHIFT       = 6;
#endif

// ====================================================================================================================
// Common constants
// ====================================================================================================================

static constexpr uint64_t MAX_UINT64 =                  0xFFFFFFFFFFFFFFFFU;
static constexpr uint32_t MAX_UINT =                            0xFFFFFFFFU; ///< max. value of unsigned 32-bit integer
static constexpr int      MAX_INT =                              2147483647; ///< max. value of signed 32-bit integer
static constexpr uint8_t  MAX_UCHAR =                                   255;
static constexpr uint8_t  MAX_SCHAR =                                   127;
static constexpr double   MAX_DOUBLE =                             1.7e+308; ///< max. value of double-type value

static constexpr Distortion MAX_DISTORTION = std::numeric_limits<Distortion>::max();

// ====================================================================================================================
// Coding tool configuration
// ====================================================================================================================
// Most of these should not be changed - they resolve the meaning of otherwise magic numbers.

static constexpr int MAX_GOP            = 64;   // max. value of hierarchical GOP size
static constexpr int MAX_NUM_REF_PICS   = 29;   // max. number of pictures used for reference
static constexpr int MAX_NUM_REF        = 16;   // max. number of entries in picture reference list
static constexpr int MAX_NUM_ACTIVE_REF = 15;   // maximum number of active reference pictures
static constexpr int IBC_REF_IDX        = MAX_NUM_ACTIVE_REF;

// Array indexed by reference list index and reference picture index
template<class T> using RefSetArray = T[NUM_REF_PIC_LIST_01][MAX_NUM_REF];

static constexpr int MAX_QP =                                          63;
static constexpr int NOT_VALID =                                       -1;


static constexpr int AMVP_MAX_NUM_CANDS =                               2; ///< AMVP: advanced motion vector prediction - max number of final candidates
static constexpr int AMVP_MAX_NUM_CANDS_MEM =                           3; ///< AMVP: advanced motion vector prediction - max number of candidates
#if INTER_RM_SIZE_CONSTRAINTS
static constexpr int AMVP_DECIMATION_FACTOR =                           1;
#else
static constexpr int AMVP_DECIMATION_FACTOR =                           2;
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
static const int TMVP_REFINE_OFF_SET_TARGET_REF_IDX = -2025;
static const int TMVP_REFINE_PRE_SET_TARGET_REF_IDX = -1983;
#endif
#if CMVP
static constexpr int NUM_ADD_CMVP_CANDS =                               4; ///< CMVP
#endif
#if NON_ADJACENT_MRG_CAND || JVET_AE0169_BIPREDICTIVE_IBC
static constexpr int LAST_MERGE_IDX_CABAC =                              5;
#endif
static constexpr int MRG_MAX_NUM_CANDS =                                 6
#if NON_ADJACENT_MRG_CAND
                                       +                                12
#endif
#if CMVP
                                       +                NUM_ADD_CMVP_CANDS
#endif
                                                                          ; ///< MERGE
#if AFFINE_MERGE_CAND_EXT
static constexpr int AFF_NON_ADJACENT_DIST =                            4;
static constexpr int AFF_MAX_NON_ADJACENT_INHERITED_CANDS =             6;
static constexpr int RMVF_CUSIZE_THRED =                              128;
static constexpr int RMVF_DISTANCE_THRED =                            256;
static constexpr int RMVF_NUM_SUBBLK_THRED =                          255;
#endif
#if AFFINE_MERGE_CAND_EXT || AFFINE_DMVR
static constexpr int RMVF_MV_RANGE =                            (1 << 12);
static constexpr int RMVF_PARAM_THRED =                         (1 << 20);
#endif   
#if CMVP
static constexpr int NUM_ADD_AFF_CONS_CMVP_CANDS = 2;
#endif
#if AFFINE_MERGE_CAND_EXT
static constexpr int MAX_NUM_AFFHMVP_ENTRIES_ONELIST =                   5;
static constexpr int MAX_NUM_AFFHMVP_ENTRIES         =                  MAX_NUM_AFFHMVP_ENTRIES_ONELIST * 2;
static constexpr int MAX_NUM_AFF_HMVP_CANDS          =                   7;
static constexpr int MAX_NUM_AFF_INHERIT_HMVP_CANDS  =                   9;
static constexpr int AFF_PARA_STORE_BITS             =                  16;
static constexpr int AFF_PARA_SHIFT                  =                   0;
#endif
#if INCREASED_AFFINE_MERGE_CAND_NUM
static constexpr int MORE_AFFINE_MRG_CAND_NUM        =                  10;
#endif
static constexpr int AFFINE_MRG_MAX_NUM_CANDS =                          5
#if AFFINE_MERGE_CAND_EXT
                                                                       + 5 // HIST_AFF
                                                                       + 5 // AFFINE_MERGE_CAND_EXT_NUM
#endif
#if CMVP
                                             + NUM_ADD_AFF_CONS_CMVP_CANDS
#endif
#if JVET_AL0160_SBSMVP
                                                            + NUM_SUB_SMVP
#endif
#if INCREASED_AFFINE_MERGE_CAND_NUM
                                                + MORE_AFFINE_MRG_CAND_NUM
#endif
                                                                         ; ///< AFFINE MERGE
#if AFFINE_MMVD
static const int    AF_MMVD_BASE_NUM =                                  1;
static const int    AF_MMVD_STEP_NUM =                                  5; // number of distance offset
static const int    AF_MMVD_OFFSET_DIR =                                4; // 00: (+, 0); 01: (-, 0); 10: (0, +); 11 (0, -);
static const int    AF_MMVD_MAX_REFINE_NUM = AF_MMVD_STEP_NUM * AF_MMVD_OFFSET_DIR; ///< max number of candidate from a base candidate
static const int    AF_MMVD_NUM = AF_MMVD_BASE_NUM * AF_MMVD_MAX_REFINE_NUM;        ///< total number of affine mmvd candidate
#endif
#if AMVP_MERGE_MODE
static constexpr int MAX_NUM_AMVP_CANDS_MAX_REF = MAX_NUM_REF * AMVP_MAX_NUM_CANDS_MEM;
static constexpr int AMVP_MERGE_MODE_MERGE_LIST_MAX_CANDS = 6;
static constexpr int AMVP_MERGE_MODE_REDUCED_MV_REFINE_SEARCH_ROUND = 8;
#endif
static constexpr int IBC_MRG_MAX_NUM_CANDS =                            6; ///< IBC MERGE
#if IBC_ARMC_TM
static constexpr int NUM_MERGE_CANDS =                                  20
#if CMVP
                                                      + NUM_ADD_CMVP_CANDS
#endif
                                                                          ;
static constexpr int IBC_MRG_MAX_NUM_CANDS_MEM =                        20; ///< IBC MERGE- max number of candidates 
#endif
#if GPM_BASE_CHANGE
static constexpr int GPM_LAST_MERGE_IDX_CABAC =                          5;
#endif

#if JVET_AH0135_TEMPORAL_PARTITIONING
static const int QTBTTT_TEMPO_PRED_BUFFER_SIZE      =              16;
static const int QTBTTT_TEMPO_PRED_BLOCK_RESOLUTION =              16;
static const int LOG2__BLOCK_RESOLUTION             =               4;
#endif

#if JVET_AG0145_ADAPTIVE_CLIPPING
static const int ADAPTIVE_CLIP_SHIFT_DELTA_VALUE_1 =                     5;
static const int ADAPTIVE_CLIP_SHIFT_DELTA_VALUE_0 =                     1;
#endif

static constexpr int MAX_TLAYER =                                       7; ///< Explicit temporal layer QP offset - max number of temporal layer

static constexpr int ADAPT_SR_SCALE =                                   1; ///< division factor for adaptive search range

static constexpr int MIN_TB_LOG2_SIZEY = 2;
#if TU_256
static constexpr int MAX_TB_LOG2_SIZEY = 8;
#else
static constexpr int MAX_TB_LOG2_SIZEY = 6;
#endif

static constexpr int MIN_TB_SIZEY = 1 << MIN_TB_LOG2_SIZEY;
static constexpr int MAX_TB_SIZEY = 1 << MAX_TB_LOG2_SIZEY;

static constexpr int MAX_NESTING_NUM_LAYER =                           64;

static constexpr int MAX_VPS_LAYERS =                                  64;
static constexpr int MAX_VPS_SUBLAYERS =                                7;
static constexpr int MAX_NUM_OLSS =                                   256;
static constexpr int MAX_VPS_OLS_MODE_IDC =                             2;

static constexpr int MAX_NUM_VPS = 16;
static constexpr int MAX_NUM_SPS = 16;
static constexpr int MAX_NUM_PPS      = 64;
static constexpr int NUM_APS_TYPE_LEN = 3;   // Currently APS Type has 3 bits
static constexpr int MAX_NUM_APS_TYPE = 8;   // Currently APS Type has 3 bits so the max type is 8

static constexpr int MAX_NUM_NN_POST_FILTERS =                          8;

#if TU_256
static constexpr int MAX_INTRA_SIZE =                                  128;
static constexpr int MIP_MAX_WIDTH =                                   MAX_INTRA_SIZE;
static constexpr int MIP_MAX_HEIGHT =                                  MAX_INTRA_SIZE;
#else
static constexpr int MIP_MAX_WIDTH =                                   MAX_TB_SIZEY;
static constexpr int MIP_MAX_HEIGHT =                                  MAX_TB_SIZEY;
#endif
#if PDP
static const int MAX_PDP_SIZE =                                   32;
static const int PDP_NUM_MODES =                                  67;
static const int PDP_NUM_SIZES =                                  18;
static const int PDP_NUM_GROUPS =                                 67;
static const int PDP_SHORT_TH[3] =                     { 0, 19, 49 };
#endif
#if PDP
static constexpr int                       MPM_SORT_TEMPLATE_SIZE = 1;
static constexpr int                       NUM_PDP_MODES          = 6;
#endif
#if JVET_AB0157_INTRA_FUSION
static const int SIZE_CONSTRAINT = 32;
#endif
#if CCSAO
#define          MAX_CCSAO_SET_NUM                                  4
static const int MAX_CCSAO_CAND_POS_Y        =                      9;
static const int MAX_CCSAO_CAND_POS_Y_BITS   =                      4;
static const int MAX_CCSAO_BAND_NUM_Y        =                     16;
static const int MAX_CCSAO_BAND_NUM_Y_BITS   =                      4;
static const int MAX_CCSAO_BAND_NUM_U        =                      4;
static const int MAX_CCSAO_BAND_NUM_U_BITS   =                      2;
static const int MAX_CCSAO_BAND_NUM_V        =                      4;
static const int MAX_CCSAO_BAND_NUM_V_BITS   =                      2;
static const int MAX_CCSAO_CLASS_NUM         =                     64;
static const int MAX_CCSAO_OFFSET_THR        =                     15;
static const int MAX_CCSAO_FILTER_LENGTH     =                      3;

static const int MAX_CCSAO_EDGE_CMP_BITS     =                      2;
static const int MAX_CCSAO_EDGE_IDC          =                      2;
static const int MAX_CCSAO_EDGE_IDC_BITS     =                      1;
static const int MAX_CCSAO_EDGE_DIR          =                      4;
static const int MAX_CCSAO_EDGE_DIR_BITS     =                      2;
static const int MAX_CCSAO_EDGE_THR          =                     16;
static const int MAX_CCSAO_EDGE_THR_BITS     =                      4;
static const int MAX_CCSAO_EDGE_NUM          =                     16;
static const int MAX_CCSAO_EDGE_NUM_BITS     =                      4;
static const int MAX_CCSAO_BAND_IDC          =                     16;
static const int MAX_CCSAO_BAND_IDC_BITS     =                      4;
static const int MAX_CCSAO_PRV_NUM           =                     16;
static const int MAX_CCSAO_PRV_NUM_BITS      =                      4;
static const int MAX_CCSAO_CTU_NUM           =                    256;
#endif
#if JVET_AJ0188_CODING_INFO_CLASSIFICATION
static constexpr int MAX_NUM_ALF_CLASSES = 24;
#else
static constexpr int MAX_NUM_ALF_CLASSES         =                     25;
#endif
#if JVET_AK0065_TALF
static const int MAX_NUM_TALF_FILTERS            =                      8;
static const int MAX_TALF_FILTER_SHAPE           =                      2;
static const int NUM_TALF_COEFF                  =                     13;
static const int TALF_SCALE_BIT                  =                      6;
static const int TALF_SBB_SIZE                   =                      4;
static const int NUM_TALF_REUSE_CANDS            =                      3;
static const int TALF_EXT_SIZE                   =                     24;
#endif
#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
static constexpr int MAX_NUM_ALF_LUMA_COEFF      =                     34 + 3 + JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT;
#else
static constexpr int MAX_NUM_ALF_LUMA_COEFF      =                     34 + JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT;
#endif
static constexpr int MAX_NUM_ALF_CHROMA_COEFF    =                     26;
static constexpr int MAX_ALF_FILTER_LENGTH       =                     13;
static constexpr int MAX_ALF_PADDING_SIZE        =                      8;
#else
static constexpr int MAX_NUM_ALF_LUMA_COEFF      =                     13;
static constexpr int MAX_NUM_ALF_CHROMA_COEFF    =                      7;
static constexpr int MAX_ALF_FILTER_LENGTH       =                      7;
static constexpr int MAX_ALF_PADDING_SIZE        =                      4;
#endif
#if JVET_AG0158_ALF_LUMA_COEFF_PRECISION
static constexpr int NUM_ALF_PRECISOIN           =                      4;
static constexpr int MIN_ALF_PRECISOIN           =                      6;
#endif
#if JVET_X0071_LONGER_CCALF
#define MAX_NUM_CC_ALF_FILTERS                                      16
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
static const     int CCALF_CROSS_CHROMA_TAPS_NUM    =               4;
#endif
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
static const     int CCALF_RESI_TAPS_NUM            =               4;
#endif
#if JVET_AI0166_CCALF_CHROMA_SAO_INPUT
static const     int CCALF_SAO_TAPS_NUM             =               4;
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT
#if JVET_AF0197_CCALF_LUMA_RESI_INPUT
static constexpr int MAX_NUM_CC_ALF_CHROMA_COEFF    =              25 + CCALF_SAO_TAPS_NUM + CCALF_CROSS_CHROMA_TAPS_NUM + CCALF_RESI_TAPS_NUM;
#else
static constexpr int MAX_NUM_CC_ALF_CHROMA_COEFF    =              25 + CCALF_SAO_TAPS_NUM + CCALF_CROSS_CHROMA_TAPS_NUM;
#endif
#else
static constexpr int MAX_NUM_CC_ALF_CHROMA_COEFF    =              25 + CCALF_SAO_TAPS_NUM;
#endif
#else
static constexpr int MAX_NUM_CC_ALF_CHROMA_COEFF    =              25;
#endif
#else
#define MAX_NUM_CC_ALF_FILTERS                                      4
static constexpr int MAX_NUM_CC_ALF_CHROMA_COEFF    =               8;
#endif
#if JVET_AH0057_CCALF_COEFF_PRECISION
static const int MAX_NUM_CCALF_PREC                 =               4;
static const int MIN_CCALF_PREC                     =               7;
#endif
static constexpr int CCALF_DYNAMIC_RANGE            =               6;
static constexpr int CCALF_BITS_PER_COEFF_LEVEL     =               3;
#if !JVET_AE0139_ALF_IMPROVED_FIXFILTER
static constexpr int ALF_FIXED_FILTER_NUM = 64;
#endif
#if JVET_AL0135_CCALF_CROSS_CHROMA_INPUT || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
static constexpr int MAX_NUM_COEFF_TRAIN_ALF_CCALF  =               std::max( MAX_NUM_ALF_LUMA_COEFF, MAX_NUM_CC_ALF_CHROMA_COEFF );
#endif
static constexpr double ALF_CHROMA_LAMBDA_SCALE_LOW = 0.4;
static constexpr int ALF_HISAPSNUM_LIMITED = 4;

#if !MULTI_PASS_DMVR_EXTENSION
static constexpr int MAX_BDOF_APPLICATION_REGION =                     16;
#endif

static constexpr int MAX_CPB_CNT =                                     32; ///< Upper bound of (cpb_cnt_minus1 + 1)
static constexpr int MAX_NUM_LAYER_IDS =                               64;
static constexpr int COEF_REMAIN_BIN_REDUCTION =                        5; ///< indicates the level at which the VLC transitions from Golomb-Rice to TU+EG(k)
static constexpr int CU_DQP_TU_CMAX =                                   5; ///< max number bins for truncated unary
static constexpr int CU_DQP_EG_k =                                      0; ///< expgolomb order

static constexpr int SBH_THRESHOLD =                                    4; ///< value of the fixed SBH controlling threshold
#if JVET_AK0093_NON_NORMATIVE_TDO
static constexpr int MAX_TDO_LAMBDA = 6;  
#endif
static constexpr int MAX_TILE_COLS = 30;   // Maximum number of tile columns
static constexpr int MAX_TILES     = 990;  // Maximum number of tiles
static constexpr int MAX_SLICES    = 1000; // Maximum number of slices per picture

#if TU_256
static constexpr int MLS_GRP_NUM =       MAX_TB_SIZEY * MAX_TB_SIZEY >> 4;  ///< Max number of coefficient groups
#else
static constexpr int MLS_GRP_NUM =                                   1024; ///< Max number of coefficient groups, max(16, 256)
#endif

static constexpr int MLS_CG_SIZE =                                      4; ///< Coefficient group size of 4x4; = MLS_CG_LOG2_WIDTH + MLS_CG_LOG2_HEIGHT


static constexpr int RVM_VCEGAM10_M =                                   4;

#if JVET_Y0116_EXTENDED_MRL_LIST
static constexpr int MAX_REF_LINE_IDX =                                13; //highest refLine offset in the list
static constexpr int MRL_NUM_REF_LINES =                                6; //number of candidates in the array
static constexpr int MULTI_REF_LINE_IDX[6] =        { 0, 1, 3, 5, 7, 12 };
#else
static constexpr int MAX_REF_LINE_IDX =                                 3; //highest refLine offset in the list
static constexpr int MRL_NUM_REF_LINES =                                3; //number of candidates in the array
static constexpr int MULTI_REF_LINE_IDX[4] =               { 0, 1, 2, 0 };
#endif
#if MRL_FAST
static constexpr double MRL_FAST_TH =                                 3.5; // Threshold for MRL cost
#endif

static constexpr int NUM_DIR                 = 16;
static constexpr int NUM_INTRA_ANGULAR_MODES = 4 * NUM_DIR + 1;
static constexpr int ANGULAR_BASE            = 2;   // First two modes and planar and DC
static constexpr int NUM_LUMA_MODE           = ANGULAR_BASE + NUM_INTRA_ANGULAR_MODES;
#if MMLM
static constexpr int NUM_LMC_MODE            = 1 + 2 + 3; ///< LMC + MDLM_T + MDLM_L + MMLM + MMLM_L + MMLM_T
#else
static constexpr int NUM_LMC_MODE            = 1 + 2;   // LMC + MDLM_T + MDLM_L
#endif
static constexpr int NUM_INTRA_MODE          = NUM_LUMA_MODE + NUM_LMC_MODE;

#if TU_256
static constexpr int NUM_EXT_LUMA_MODE =                               30;
#else
static constexpr int NUM_EXT_LUMA_MODE =                               28;
#endif

static constexpr int PLANAR_IDX = 0;                              ///< index for intra PLANAR mode
static constexpr int DC_IDX     = 1;                              ///< index for intra DC     mode
static constexpr int HOR_IDX    = (1 * NUM_DIR + ANGULAR_BASE);   ///< index for intra HORIZONTAL mode
static constexpr int DIA_IDX    = (2 * NUM_DIR + ANGULAR_BASE);   ///< index for intra DIAGONAL   mode
static constexpr int VER_IDX    = (3 * NUM_DIR + ANGULAR_BASE);   ///< index for intra VERTICAL   mode
static constexpr int VDIA_IDX   = (4 * NUM_DIR + ANGULAR_BASE);   ///< index for intra VDIAGONAL  mode
#if JVET_AJ0249_NEURAL_NETWORK_BASED
static const int PNN_IDX =                220;
static const int NUM_INDICES_REP =          2;
#endif
#if TIMD || SGPM || JVET_AH0136_CHROMA_REORDERING
static const int BDPCM_IDX =                                      162;
static const int TIMD_IDX =                                       199; ///< index for intra TIMD mode
static const int DIMD_MAX_TEMP_SIZE =                               4;
static const int EXT_HOR_IDX =                                     34;
static const int EXT_DIA_IDX =                                     66;
static const int EXT_VER_IDX =                                     98;
static const int EXT_VDIA_IDX =                                   130;
static const size_t TIMD_FUSION_NUM =                               3;
static const int INVALID_TIMD_IDX =                                -1;
#define MAP131TO67( mode )                 (mode<2?mode:((mode>>1)+1))
#define MAP67TO131( mode )                 (mode<2?mode:((mode<<1)-2))
#if TIMD
static const int TIMDM_IDX =                             TIMD_IDX + 1; // index for intra TIMD merge mode
static const int NUM_TIMD_MERGE_CUS   =                       99 + 13;
static const int NUM_TIMD_MERGE_MODES =                             1;
static const size_t TIMD_MERGE_MAX_NONADJACENT =                   42;
#endif
#else
static const int BDPCM_IDX =                  (5 * (NUM_DIR - 1) + 2); ///< index for intra VDIAGONAL  mode
#endif
static constexpr int NUM_BDPCM_MODES = 2;
static constexpr int NOMODE_IDX = MAX_UCHAR;                      ///< indicating uninitialized elements

#if INTRA_OBMC
enum INTRA_OBMC_NEIGH_STATE
{
  INTRA_OBMC_BOTH_NEIGH_AVAIL = 0,
  INTRA_OBMC_ONLY_ABOVE_AVAIL = 1,
  INTRA_OBMC_ONLY_LEFT_AVAIL = 2
};
#endif

#if JVET_AK0059_MDIP
static const int MDIP_NUM =                                         1;
static const int EXCLUDING_MODE_NUM =                               20;
static const int REMOVAL_NUM =                                      32;
#endif

static constexpr int NUM_CHROMA_MODE = (5 + NUM_LMC_MODE)
#if DIMD
                                     + 1
#endif
                                                         ; ///< total number of chroma modes
#if JVET_AH0136_CHROMA_REORDERING
static constexpr int NUM_NONLM_CHROMA_MODE = NUM_CHROMA_MODE - NUM_LMC_MODE; ///< total number of non-LM chroma modes
#endif
static constexpr int LM_CHROMA_IDX = NUM_LUMA_MODE; ///< chroma mode index for derived from LM mode
#if MMLM
static constexpr int MMLM_CHROMA_IDX = LM_CHROMA_IDX + 1; ///< MDLM_L
static constexpr int MDLM_L_IDX = LM_CHROMA_IDX + 2; ///< MDLM_L
static constexpr int MMLM_L_IDX = LM_CHROMA_IDX + 3; ///< MDLM_T
static constexpr int MDLM_T_IDX = LM_CHROMA_IDX + 4; ///< MDLM_L
static constexpr int MMLM_T_IDX = LM_CHROMA_IDX + 5; ///< MDLM_T
#else
static constexpr int MDLM_L_IDX =                          LM_CHROMA_IDX + 1; ///< MDLM_L
static constexpr int MDLM_T_IDX =                          LM_CHROMA_IDX + 2; ///< MDLM_T
#endif

#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
static const int BVD_CODING_GOLOMB_ORDER = 1;
static const int BVD_IBC_MAX_PREFIX = 16;
#if JVET_Z0131_IBC_BVD_BINARIZATION
static const int NUM_HOR_BVD_CTX = 5;
static const int NUM_VER_BVD_CTX = 5;
static const int HOR_BVD_CTX_OFFSET = 0;
static const int VER_BVD_CTX_OFFSET = 6;
#endif
#endif

#if DIMD
static constexpr int DIMD_CHROMA_IDX =                     NUM_INTRA_MODE; ///< chroma mode index for DIMD chroma
#endif
static constexpr int DM_CHROMA_IDX         =               NUM_INTRA_MODE
#if DIMD
                                           +               1 // DIMD mode
#endif
                                                           ; ///< chroma mode index for derived from luma intra mode

static constexpr int NUM_CHROMA_INTRA_MODE =               DM_CHROMA_IDX + 1;

#if INTRA_CHROMA_ENCODER_OPT
static constexpr int MIN_CHROMA_INTRA_RD_CHECKS =        12; ///< min number of RD checks for chroma intra modes
static constexpr int MAX_CHROMA_INTRA_RD_CHECKS =        29; ///< max number of RD checks for chroma intra modes
static constexpr int MAX_NORMAL_CHROMA_INTRA_RD_CHECKS = 10; ///< max number of RD checks for normal chroma intra modes (dimd and modes from vvc)
#endif
#if JVET_AH0136_CHROMA_REORDERING
static const int NUM_CHROMA_TM_LINES_IN_REORDERING = 1;
static const int NUM_CHROMA_LIST_MODE = 6 // orginal modes (non-CCP modes)
                                      + 5 // collocated modes (center and 4 corners)
                                      + 5 // neighboring modes (L, T, TR, BL, TL)
  ;
#endif
#if JVET_Y0142_ADAPT_INTRA_MTS
static constexpr uint32_t  MTS_TH_COEFF[2] = { 6, 32 };
static constexpr uint32_t  MTS_NCANDS[3] = { 1, 4, 6 };
static constexpr uint32_t  NUM_TRAFO_MODES_MTS =                            8;
#else
static constexpr uint32_t  NUM_TRAFO_MODES_MTS =                            6; ///< Max Intra CU size applying EMT, supported values: 8, 16, 32, 64, 128
#endif
#if TU_256
static constexpr uint32_t  MTS_INTRA_MAX_CU_SIZE =                        256; ///< Max Intra CU size applying EMT, supported values: 8, 16, 32, 64, 128, 256
static constexpr uint32_t  MTS_INTER_MAX_CU_SIZE =                        256; ///< Max Inter CU size applying EMT, supported values: 8, 16, 32, 64, 128, 256
#else
static constexpr uint32_t  MTS_INTRA_MAX_CU_SIZE =                         32; ///< Max Intra CU size applying EMT, supported values: 8, 16, 32, 64, 128
static constexpr uint32_t  MTS_INTER_MAX_CU_SIZE =                         32; ///< Max Inter CU size applying EMT, supported values: 8, 16, 32, 64, 128
#endif
#if SECONDARY_MPM
static constexpr int NUM_PRIMARY_MOST_PROBABLE_MODES = 6;
static constexpr int NUM_SECONDARY_MOST_PROBABLE_MODES = 16;
static constexpr int NUM_MOST_PROBABLE_MODES = NUM_PRIMARY_MOST_PROBABLE_MODES + NUM_SECONDARY_MOST_PROBABLE_MODES;
#else
static constexpr int NUM_MOST_PROBABLE_MODES = 6;
#endif
static constexpr int NUM_NON_MPM_MODES = NUM_LUMA_MODE - NUM_MOST_PROBABLE_MODES;

static constexpr int LM_SYMBOL_NUM = (1 + NUM_LMC_MODE);

static constexpr int MAX_NUM_MIP_MODE =                                32; ///< maximum number of MIP pred. modes
static constexpr int FAST_UDI_MAX_RDMODE_NUM = (NUM_LUMA_MODE + MAX_NUM_MIP_MODE); ///< maximum number of RD comparison in fast-UDI estimation loop

#if DERIVE_VIPM
#define DERIVE_2ND_VIPM (JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS || JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION || JVET_AK0222_SGPM_DIMD_LFNST || JVET_AJ0249_NEURAL_NETWORK_BASED)
#endif

#if SGPM
static constexpr int SGPM_CAND_NUM =                                   16;
#if RSGPM
#if !SECONDARY_MPM
static constexpr int NUM_PRIMARY_MOST_PROBABLE_MODES =                  6;
#endif
static constexpr int RSGPM_CAND_NUM =                                   4;
static constexpr int SGPM_NUM = RSGPM_CAND_NUM + SGPM_CAND_NUM;
#else
static constexpr int SGPM_NUM = SGPM_CAND_NUM;
#endif
#if JVET_AK0222_SGPM_DIMD_LFNST
static const int SGPM_VIPM_TH =                                         2;
static const int MAX_SGPM_VIPM_SIZE =                                 256;
#endif
#endif

#if JVET_AK0217_INTRA_MTSS
static constexpr int MIN_MTSS_SIZE =                                  128;
#if SGPM
static constexpr int MIN_SGPM_MTSS_SIZE =                             256;
#endif
static constexpr int MTSS_LIST_SIZE =                                   3;
static constexpr int MTSS_CAND_NUM[2]=                           { 1, 3 };
#endif

static constexpr int LFNST_LAST_SIG_LUMA =                              1;
static constexpr int LFNST_LAST_SIG_CHROMA =                            1;
#if JVET_AG0061_INTER_LFNST_NSPT
static constexpr int LFNST_LAST_SIG_LUMA_INTER =                        1;
static constexpr int LFNST_LAST_SIG_CHROMA_INTER =                      0;
#endif
static constexpr int NUM_LFNST_INTRA_MODES = NUM_LUMA_MODE + NUM_EXT_LUMA_MODE;
#if JVET_W0119_LFNST_EXTENSION
static constexpr int NUM_LFNST_NUM_PER_SET =                            4;
#else
static constexpr int NUM_LFNST_NUM_PER_SET =                            3;
#endif

#if JVET_W0119_LFNST_EXTENSION
static constexpr uint32_t L16W =                                       96;
static constexpr uint32_t L16H =                                       32;
static constexpr uint32_t L8W =                                        64;
static constexpr uint32_t L8H =                                        32;
#endif

#if NSPT_GROUPS
static constexpr int NUM_NSPT_BLOCK_TYPES   =                           3;   ///< 0:Regular 1:Mixed 2:Inter/ITMP
static constexpr int NUM_NSPT_CLUSTERS_4x4  =                         245;
static constexpr int NUM_NSPT_CLUSTERS_4x8  =                         245;
static constexpr int NUM_NSPT_CLUSTERS_8x4  =                         221;
static constexpr int NUM_NSPT_CLUSTERS_8x8  =                         245;
static constexpr int NUM_NSPT_CLUSTERS_4x16 =                         213;
static constexpr int NUM_NSPT_CLUSTERS_16x4 =                         183;
static constexpr int NUM_NSPT_CLUSTERS_8x16 =                         213;
static constexpr int NUM_NSPT_CLUSTERS_16x8 =                         194;
#if JVET_AE0086_LARGE_NSPT
static constexpr int NUM_NSPT_CLUSTERS_4x32 =                         149;
static constexpr int NUM_NSPT_CLUSTERS_32x4 =                         113;
static constexpr int NUM_NSPT_CLUSTERS_8x32 =                         149;
static constexpr int NUM_NSPT_CLUSTERS_32x8 =                         127;
#endif
#endif

static constexpr int CABAC_INIT_PRESENT_FLAG =                          1;

static constexpr int MV_FRACTIONAL_BITS_INTERNAL = 4;
static constexpr int MV_FRACTIONAL_BITS_SIGNAL   = 2;
static constexpr int MV_FRACTIONAL_BITS_DIFF     = MV_FRACTIONAL_BITS_INTERNAL - MV_FRACTIONAL_BITS_SIGNAL;
static constexpr int LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS_SIGNAL = 1 << MV_FRACTIONAL_BITS_SIGNAL;
static constexpr int MV_FRAC_BITS_LUMA                                     = MV_FRACTIONAL_BITS_INTERNAL;
static constexpr int MV_FRAC_BITS_CHROMA                                   = MV_FRACTIONAL_BITS_INTERNAL + 1;
static constexpr int MV_FRAC_MASK_LUMA                                     = (1 << MV_FRAC_BITS_LUMA) - 1;
static constexpr int MV_FRAC_MASK_CHROMA                                   = (1 << MV_FRAC_BITS_CHROMA) - 1;
static constexpr int LUMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS        = 1 << MV_FRAC_BITS_LUMA;
static constexpr int CHROMA_INTERPOLATION_FILTER_SUB_SAMPLE_POSITIONS      = 1 << MV_FRAC_BITS_CHROMA;

static constexpr int MAX_NUM_SUB_PICS =                         (1 << 16);
static constexpr int MAX_NUM_LONG_TERM_REF_PICS = MAX_NUM_REF;
static constexpr int NUM_LONG_TERM_REF_PIC_SPS =                        0;


static constexpr int MAX_QP_OFFSET_LIST_SIZE =                          6; ///< Maximum size of QP offset list is 6 entries
static constexpr int MAX_NUM_CQP_MAPPING_TABLES =                       3; ///< Maximum number of chroma QP mapping tables (Cb, Cr and joint Cb-Cr)
static constexpr int MIN_QP_VALUE_FOR_16_BIT   =                      -48; ////< Minimum value for QP (-6*(bitdepth - 8) ) for bit depth 16 ; actual minimum QP value is bit depth dependent
static constexpr int MAX_NUM_QP_VALUES =    MAX_QP + 1 - MIN_QP_VALUE_FOR_16_BIT; ////< Maximum number of QP values possible - bit depth dependent

// Cost mode support
static constexpr int LOSSLESS_AND_MIXED_LOSSLESS_RD_COST_TEST_QP =      0; ///< QP to use for lossless coding.
static constexpr int LOSSLESS_AND_MIXED_LOSSLESS_RD_COST_TEST_QP_PRIME =4; ///< QP' to use for mixed_lossy_lossless coding.
static constexpr int RExt__GOLOMB_RICE_ADAPTATION_STATISTICS_SETS = MAX_NUM_COMPONENT;

static constexpr int RExt__PREDICTION_WEIGHTING_ANALYSIS_DC_PRECISION = 0; ///< Additional fixed bit precision used during encoder-side weighting prediction analysis. Currently only used when high_precision_prediction_weighting_flag is set, for backwards compatibility reasons.

static constexpr int MAX_TIMECODE_SEI_SETS =                            3; ///< Maximum number of time sets

#if CTU_256
static constexpr int MAX_CU_DEPTH         = 8;   // log2(CTUSize)
#else
static constexpr int MAX_CU_DEPTH         = 7;   // log2(CTUSize)
#endif
static constexpr int MAX_CU_SIZE          = 1 << MAX_CU_DEPTH;
static constexpr int MIN_CU_LOG2          = 2;
static constexpr int MIN_CU_SIZE          = 1 << MIN_CU_LOG2;
static constexpr int MAX_CU_SIZE_IN_PARTS = MAX_CU_SIZE >> MIN_CU_LOG2;
static constexpr int MAX_NUM_PARTS_IN_CTU = MAX_CU_SIZE_IN_PARTS * MAX_CU_SIZE_IN_PARTS;
static constexpr int MIN_PU_SIZE          = 4;

// Maximum number of TUs within one CU. When max TB size is 32x32, up to 16 TUs within one CU (128x128) is supported
#if !CONVERT_NUM_TU_SPLITS_TO_CFG
static constexpr int MAX_NUM_TUS              = 16;
#endif
static constexpr int MAX_LOG2_DIFF_CU_TR_SIZE = 3;
static constexpr int MAX_CU_TILING_PARTITIONS = 1 << (2 * MAX_LOG2_DIFF_CU_TR_SIZE);

static constexpr int LOG2_VPDU_SIZE = 6;
static constexpr int VPDU_SIZE      = 1 << LOG2_VPDU_SIZE;

#if CTU_256
static constexpr int MAX_NUM_SIZES = MAX_CU_DEPTH + 1;
#else
static constexpr int MAX_NUM_SIZES = 8;
#endif

static constexpr int PIC_MARGIN = 16;

#if TU_256
static constexpr int MAX_NONZERO_TU_SIZE = 256;
#else
static constexpr int MAX_NONZERO_TU_SIZE = 32;
#endif

// returns the size of the part of a TU that is not zero'ed out
static inline constexpr int getNonzeroTuSize(int s) { return std::min(s, MAX_NONZERO_TU_SIZE); }

static constexpr int MAX_NUM_PART_IDXS_IN_CTU_WIDTH = MAX_CU_SIZE/MIN_PU_SIZE; ///< maximum number of partition indices across the width of a CTU (or height of a CTU)
static constexpr int SCALING_LIST_REM_NUM =                             6;

static constexpr int QUANT_SHIFT =                                     14; ///< Q(4) = 2^14
static constexpr int IQUANT_SHIFT =                                     6;

static constexpr int    SCALE_BITS      = 15;   // Precision for fractional bit estimates
static constexpr double FRAC_BITS_SCALE = 1.0 / (1 << SCALE_BITS);

static constexpr int SCALING_LIST_PRED_MODES = 2;
static constexpr int SCALING_LIST_NUM = MAX_NUM_COMPONENT * SCALING_LIST_PRED_MODES; ///< list number for quantization matrix

static constexpr int SCALING_LIST_START_VALUE =                         8; ///< start value for dpcm mode
static constexpr int MAX_MATRIX_COEF_NUM =                             64; ///< max coefficient number for quantization matrix
static constexpr int MAX_MATRIX_SIZE_NUM =                              8; ///< max size number for quantization matrix
static constexpr int SCALING_LIST_BITS =                                8; ///< bit depth of scaling list entries
static constexpr int LOG2_SCALING_LIST_NEUTRAL_VALUE =                  4; ///< log2 of the value that, when used in a scaling list, has no effect on quantisation
static constexpr int SCALING_LIST_DC =                                 16; ///< default DC value


#if INTER_CCCM
static const int INTER_CCCM_NUM_PARAMS        = 8;
static const int INTER_CCCM_MAX_REF_SAMPLES   = 256;
#endif
#if JVET_AA0126_GLM
static const int NUM_CCP_MODES_IN_GLM         = 3;
static const int NUM_GLM_MODE                 = 2;
static const int NUM_GLM_PATTERN              = 4;
static const int NUM_GLM_IDC                  = 5;
static const int GLM_NUM_PARAMS               = 3;
#endif
#if CONVO_CROSS_COMP_MODEL
static constexpr int CCCM_WINDOW_SIZE         = 6;
#if JVET_AL0153_ALF_CCCM
static constexpr int CCCM_ALF_NUM_PARAMS      = 11;
#endif
static constexpr int CCCM_NUM_PARAMS          = 7;
#if INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
static constexpr int CCCM_MULTI_PRED_FILTER_NUM_PARAMS = 10;
static constexpr int CCCM_MULTI_PRED_FILTER_NUM_PARAMS2 = 11;
static constexpr int CCCM_NO_SUB_NUM_PARAMS   = 11;
#endif
#if EIP
static const int REGULARIZED_EIP_L2_SAMPLE_THRESHOLD = 2024;
static const int REGULARIZED_EIP_L2_SMALL = 192;
static const int REGULARIZED_EIP_L2_LARGE = 128;
static const int EIP_IDX =                                        230;
static const int MAX_EIP_SIZE =                                    32;
static const int EIP_FILTER_TAP =                                  15;
static const int EIP_FILTER_SIZE =                                  7;

static const int MAX_EIP_REF_SIZE =   EIP_FILTER_SIZE  + MAX_EIP_SIZE;

static const int MAX_NUM_HEIP_CANDS =                               6;
static const int MAX_MERGE_EIP =                                   12;
static const int NUM_EIP_MERGE_SIGNAL =                             6;
static const int EIP_TPL_SIZE =                                     1;
static const int NUM_EIP_BASE_RECOTYPE =                            3;
static const int NUM_EIP_MM = 9;
static const int NUM_EIP_COMB = NUM_EIP_SHAPE * NUM_EIP_BASE_RECOTYPE;
static const int NUM_DERIVED_EIP                  = (NUM_EIP_SHAPE * 3) + NUM_EIP_MM;
static const int L2_MM_EIP_REG[6] = { 320, 288, 256, 224, 192, 128 };
static const int L2_MM_SAMPLE_THR[5] = { 128, 256, 512, 1024, 2048 };
static const int MAX_EIP_DERIVED_SIZE      = 8;
static const double EIP_LNFST_MTS_RATE = 1.5;
static const double ENC_EIP_SAD_CHK_RATE = 1.1;
// max number of parameters used in CCCM related methods
static const int CCCM_NUM_PARAMS_MAX =              EIP_FILTER_TAP;
#elif JVET_AL0153_ALF_CCCM
static constexpr int CCCM_NUM_PARAMS_MAX      = CCCM_ALF_NUM_PARAMS; // Max number of cccm parameters in various cccm modes
#elif INTRA_CHROMA_CCCM || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
static constexpr int CCCM_NUM_PARAMS_MAX      = CCCM_NO_SUB_NUM_PARAMS; // Max number of cccm parameters in various cccm modes
#elif INTER_CCCM
static constexpr int CCCM_NUM_PARAMS_MAX      = INTER_CCCM_NUM_PARAMS; // Max number of cccm parameters in various cccm modes
#else
static constexpr int CCCM_NUM_PARAMS_MAX      = CCCM_NUM_PARAMS;
#endif
static constexpr int CCCM_MIN_PU_SIZE         = 0; // Set to 0 for no size restriction
static constexpr int CCCM_REF_LINES_ABOVE_CTU = 0; // Number of chroma lines allowed to be included in the reference area above the CTU (0: no restrictions)
static constexpr int CCCM_FILTER_PADDING      = 1; // E.g. 3x3 filter needs one padded sample
#if JVET_AL0153_ALF_CCCM
static constexpr int CCCM_REF_SAMPLES_MAX     = 4 * ( 2 * CCCM_WINDOW_SIZE * ( 2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE ) );
#else
static constexpr int CCCM_REF_SAMPLES_MAX     = ( 2 * CCCM_WINDOW_SIZE * ( 2 * MAX_CU_SIZE + CCCM_WINDOW_SIZE ) );
#endif
static constexpr int CCCM_MATRIX_BITS_HBD     = 32;
static constexpr int CCCM_DECIM_BITS_HBD      = 22;
static constexpr int CCCM_MATRIX_BITS         = 22;
static constexpr int CCCM_DECIM_BITS          = 16;
static constexpr int CCCM_DECIM_ROUND         = ( 1 << (CCCM_DECIM_BITS - 1 ) );
#if JVET_Z0050_CCLM_SLOPE
#if MMLM
static constexpr int NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ = 10;
#else
static constexpr int NUM_CCP_MODES_IN_CCLM_SLOPE_ADJ = 5;
#endif
#endif
#if INTRA_CHROMA_CCCM
#if MMLM
static constexpr int NUM_CCP_MODES_IN_CCCM    = 6;
#else
static constexpr int NUM_CCP_MODES_IN_CCCM    = 3;
#endif
static constexpr int NUM_CCCM_MODES           = 5;
static constexpr int TOTAL_NUM_CCCM_MODES     = NUM_CCP_MODES_IN_CCCM * NUM_CCCM_MODES;
static constexpr int MAX_CCCM_RD_CHECKS       = 11; // max number of RD checks for cccm modes
#endif
static constexpr int CCCM_LOC_SHIFT           = 3;
static constexpr int CCCM_LOC_OFFSET          = (1 << CCCM_LOC_SHIFT);
static constexpr int CCCM_NUM_PRED_FILTER     = 5; // Buffer size to store downsampled luma samples
#if JVET_AD0120_LBCCP
static const int LBCCP_MM_MODE_NUM = NUM_CCCM_MODES + 1;// multi-model TL mode of CCLM, and five CCCM variants (i.e., CCCM w/ subsample, CCCM w/o subsample, and three more from CCCM_MDF)
#endif
#if JVET_AJ0237_INTERNAL_12BIT
#define DECIM_BITS(x)                           ( (x) > 10 ? CCCM_DECIM_BITS_HBD : CCCM_DECIM_BITS )
#endif
#endif

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
static constexpr int MAX_DDCCP_CAND_LIST_SIZE = 6; // 2 CCCM-S, 2 CCCM-M, 1 GLCCCM-S, 1 CCLM-S
static constexpr int MAX_DDCCP_FUSION_NUM     = 12;
#endif

#if TU_256
static constexpr int LAST_SIGNIFICANT_GROUPS =                         16;
#else
static constexpr int LAST_SIGNIFICANT_GROUPS =                         14;
#endif

static constexpr int AFFINE_SUBBLOCK_SIZE = 4;   // Minimum affine MC block size

static constexpr int MMVD_MRG_MAX_RD_NUM =                              MRG_MAX_NUM_CANDS;
static constexpr int MMVD_MRG_MAX_RD_BUF_NUM =                          (MMVD_MRG_MAX_RD_NUM + 1);///< increase buffer size by 1

#if JVET_AG0117_CABAC_SPATIAL_TUNING
static constexpr int CABAC_SPATIAL_MAX_BINS =                        128;
static constexpr int CABAC_SPATIAL_MAX_BINS_PER_CTX =                  4;
#endif
#if JVET_AK0097_LAST_POS_SIGNALING 
static const uint32_t SECONDARY_PREFIX_START_SIZE =                    8;
static const uint32_t ID_SUFFIX_CTX_START_SIZE =                      16;
#endif
union MmvdIdx
{
  using T = uint8_t;

  static constexpr int LOG_REFINE_STEP = 3;
  static constexpr int REFINE_STEP     = 1 << LOG_REFINE_STEP;
  static constexpr int LOG_BASE_MV_NUM = 1;
  static constexpr int BASE_MV_NUM     = 1 << LOG_BASE_MV_NUM;
  static constexpr int MAX_REFINE_NUM  = 4 * REFINE_STEP;
  static constexpr int ADD_NUM         = MAX_REFINE_NUM * BASE_MV_NUM;
  static constexpr int INVALID         = std::numeric_limits<T>::max();

  struct
  {
    T baseIdx : LOG_BASE_MV_NUM;
    T step : LOG_REFINE_STEP;
    T position : 2;
  } pos;
  T val;
};

static_assert(sizeof(MmvdIdx::val) == sizeof(MmvdIdx::pos), "MmvdIdx::val is not wide enough");

#if JVET_AA0061_IBC_MBVD
static constexpr int LAST_MERGE_MMVD_IDX_CABAC =                       5;
#endif

static constexpr int MAX_TU_LEVEL_CTX_CODED_BIN_CONSTRAINT_LUMA =      28;
static constexpr int MAX_TU_LEVEL_CTX_CODED_BIN_CONSTRAINT_CHROMA =    28;

#if MULTI_PASS_DMVR
#if MULTI_PASS_DMVR_EXTENSION
static constexpr int BDOF_SUBPU_DIM_LOG2          =                     2;
static constexpr int BDOF_SUBPU_AREA_THRESHOLD16  =                   512;
static constexpr int BDOF_SUBPU_AREA_THRESHOLD0   =                   256;
static constexpr int BDOF_SUBPU_AREA_THRESHOLD1   =                   512;
static constexpr int BDOF_SUBPU_AREA_THRESHOLDAFFINE0   =               0;
#else
static constexpr int BDOF_SUBPU_DIM_LOG2          =                     3;
#endif
static constexpr int BDOF_SUBPU_DIM               =                     (1 << BDOF_SUBPU_DIM_LOG2);
static constexpr int BDOF_SUBPU_MAX_NUM           =                     ((MAX_CU_SIZE * MAX_CU_SIZE) >> (BDOF_SUBPU_DIM_LOG2 << 1));
static constexpr int BDOF_SUBPU_STRIDE            =                     (MAX_CU_SIZE >> BDOF_SUBPU_DIM_LOG2);
static constexpr int BDOF_SUBPU_SIZE              =                     (1 << (BDOF_SUBPU_DIM_LOG2 << 1));
static constexpr int BIO_EXTEND_SIZE              =                     3;
#else
static constexpr int BIO_EXTEND_SIZE              =                     1;
#if GPM_EXTENSION
static constexpr int BDOF_SUBPU_MAX_NUM           =                   1024; // for compile purpose only
#endif
#endif
static constexpr int BIO_TEMP_BUFFER_SIZE         =                     (MAX_CU_SIZE + 2 * BIO_EXTEND_SIZE) * (MAX_CU_SIZE + 2 * BIO_EXTEND_SIZE);
#if MULTI_PASS_DMVR_EXTENSION
static const int BDOF_DMVR_MAX_ITER           =                     3;
#else
static const int BDOF_DMVR_MAX_ITER           =                     2;
#endif

#if MULTI_PASS_DMVR_EXTENSION
#if INTER_RM_SIZE_CONSTRAINTS
static constexpr int AFFINE_SUBPU_DIM_LOG2        =                     2;
#else
static constexpr int AFFINE_SUBPU_DIM_LOG2        =                     3;
#endif
static constexpr int AFFINE_SUBPU_DIM             =                     (1 << AFFINE_SUBPU_DIM_LOG2);
static constexpr int AFFINE_SUBPU_MAX_NUM         =                     ((MAX_CU_SIZE * MAX_CU_SIZE) >> (AFFINE_SUBPU_DIM_LOG2 << 1));
static constexpr int AFFINE_SUBPU_STRIDE          =                     (MAX_CU_SIZE >> AFFINE_SUBPU_DIM_LOG2);
enum AFFINE_SUBPU_BDOF_USAGE
{
  AFFINE_SUBPU_BDOF_NOT_APPLY = 0,
  AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV = 1,
  AFFINE_SUBPU_BDOF_APPLY_WITHOUT_STORE_MV = 2,
  AFFINE_SUBPU_BDOF_APPLY_RESERVE
};
#endif

static constexpr int PROF_BORDER_EXT_W            =                     1;
static constexpr int PROF_BORDER_EXT_H            =                     1;

static constexpr int BCW_LOG2_WEIGHT_BASE = 3;
static constexpr int BCW_WEIGHT_BASE      = 1 << BCW_LOG2_WEIGHT_BASE;
static constexpr int BCW_NUM              = 5;             // the number of weight options
static constexpr int BCW_DEFAULT          = BCW_NUM / 2;   // Default weighting index representing for w=0.5
static constexpr int BCW_SIZE_CONSTRAINT  = 256;           // disabling Bcw if cu size is smaller than 256
static constexpr int BCW_INV_BITS         = 16;
static constexpr double BCW_COST_TH         = 1.05;

static constexpr double AMVR_FAST_4PEL_TH = 1.06;

#if NON_ADJACENT_MRG_CAND
static const int MAX_NUM_HMVP_CANDS =                              5; ///< maximum number of HMVP candidates to be stored and used in merge list
#else
static const int MAX_NUM_HMVP_CANDS =                              (MRG_MAX_NUM_CANDS-1); ///< maximum number of HMVP candidates to be stored and used in merge list
#endif
static constexpr int MAX_NUM_HMVP_AVMPCANDS =                          4; ///< maximum number of HMVP candidates to be used in AMVP list
#if IBC_ARMC_TM
static constexpr int MAX_NUM_HMVP_IBC_CANDS =                          25; ///< maximum number of HMVP candidates to be stored and used in IBC merge list
#endif

static constexpr int ALF_VB_POS_ABOVE_CTUROW_LUMA = 4;
static constexpr int ALF_VB_POS_ABOVE_CTUROW_CHMA = 2;

static constexpr int MAX_ENCODER_DEBLOCKING_QUALITY_LAYERS =           8 ;

#if SHARP_LUMA_DELTA_QP
static constexpr uint32_t LUMA_LEVEL_TO_DQP_LUT_MAXSIZE =                1024; ///< max LUT size for QP offset based on luma

#endif
static constexpr int DMVR_SUBCU_WIDTH_LOG2  = 4;
static constexpr int DMVR_SUBCU_HEIGHT_LOG2 = 4;
static constexpr int DMVR_SUBCU_WIDTH       = 1 << DMVR_SUBCU_WIDTH_LOG2;
static constexpr int DMVR_SUBCU_HEIGHT      = 1 << DMVR_SUBCU_HEIGHT_LOG2;
static constexpr int MAX_NUM_SUBCU_DMVR = MAX_CU_SIZE * MAX_CU_SIZE >> (DMVR_SUBCU_WIDTH_LOG2 + DMVR_SUBCU_HEIGHT_LOG2);
#if MULTI_PASS_DMVR
static constexpr int DMVR_SUBPU_STRIDE       = (MAX_CU_SIZE >> DMVR_SUBCU_WIDTH_LOG2);
static constexpr int MAX_NUM_SUBCU_DMVR_LOG2 = MAX_CU_DEPTH + MAX_CU_DEPTH - DMVR_SUBCU_WIDTH_LOG2 - DMVR_SUBCU_HEIGHT_LOG2;
#endif

static constexpr int DMVR_RANGE = 2;
static constexpr int DMVR_SPAN  = 2 * DMVR_RANGE + 1;
static constexpr int DMVR_AREA  = DMVR_SPAN * DMVR_SPAN;

static constexpr int DMVR_ENC_SELECT_SIZE_THR = 64;
static constexpr double DMVR_ENC_SELECT_FRAME_RATE_THR = 30.0;

#if AFFINE_DMVR
static constexpr int DMVR_4_AFFINE_SUBCU_WIDTH = 8;
static constexpr int DMVR_4_AFFINE_SUBCU_HEIGHT = 8;
static const int DMVR_PARA_BASE_NUM = 3;
static const int PARA_PRECISION_BIT = 2;
#if !AFFINE_PARA_REFINEMENT_SEARCH_ENHANCE
static const int DMVR_PARA_ROUND_NUM_BASE0 = 7;
static const int DMVR_PARA_ROUND_NUM_BASE1 = 2;
static const int DMVR_PARA_ROUND_NUM_BASE2 = 1;
static const double TH_COST = 0.90;
#else
static const int DMVR_PARA_ROUND_NUM = 5;
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
static const int AFFINE_ADAPTIVE_DMVR_MAX_CAND  =  1;
static const int AFFINE_ADAPTIVE_DMVR_INIT_SIZE =  1;
static const int AFFINE_DMVR_INT_SRCH_RANGE     =  2;
static const int AFFINE_DMVR_SEARCH_RANGE       =  3;
#endif
#endif

//QTBT high level parameters
//for I slice luma CTB configuration para.
static constexpr int    MAX_BT_DEPTH  =                                 4;      ///<  <=7
                                                                            //for P/B slice CTU config. para.
static constexpr int    MAX_BT_DEPTH_INTER =                            4;      ///< <=7
                                                                            //for I slice chroma CTB configuration para. (in luma samples)
static constexpr int    MAX_BT_DEPTH_C      =                           0;      ///< <=7
static constexpr int    MIN_DUALTREE_CHROMA_WIDTH  =                    4;
static constexpr int    MIN_DUALTREE_CHROMA_SIZE   =                   16;
static constexpr SplitSeries SPLIT_BITS         =                       5;
static constexpr SplitSeries SPLIT_DMULT        =                       5;
static constexpr SplitSeries SPLIT_MASK         =                      31;      ///< = (1 << SPLIT_BITS) - 1

static constexpr int    SKIP_DEPTH =                                    3;
static constexpr int    PICTURE_DISTANCE_TH =                           1;
static constexpr int    FAST_SKIP_DEPTH =                               2;

static constexpr double PBINTRA_RATIO     =                             1.1;
#if JVET_AC0104_IBC_BVD_PREDICTION
static constexpr int    THRES_TRANS =                                  16;
#endif
static constexpr int    NUM_MRG_SATD_CAND =                             4;
#if JVET_AA0061_IBC_MBVD
static constexpr int    NUM_IBC_MRG_RDO_CAND =                          3;
#endif
static constexpr double MRG_FAST_RATIO    =                             1.25;
static constexpr int    NUM_AFF_MRG_SATD_CAND =                         2;

#if MULTI_PASS_DMVR
static constexpr int    BDMVR_INTME_RANGE                    =            8; ///< Bilateral matching search range (n represents for -n pel to n pel, inclusive)
static constexpr int    BDMVR_INTME_STRIDE                   = (BDMVR_INTME_RANGE << 1) + 1; ///< Bilateral matching search stride
static constexpr int    BDMVR_INTME_AREA                     = BDMVR_INTME_STRIDE * BDMVR_INTME_STRIDE; ///< Bilateral matching search area
static constexpr int    BDMVR_INTME_CENTER                   = BDMVR_INTME_STRIDE * BDMVR_INTME_RANGE + BDMVR_INTME_RANGE; ///< Bilateral matching search area center
static constexpr int    BDMVR_SIMD_IF_FACTOR                 =            8; ///< Specify the pixel alignment factor for SIMD IF. (Usually this factor is 8)
#if SPEEDUP_BDMVR_SQUARE_SEARCH
static constexpr int    BDMVR_INTME_MAX_NUM_SEARCH_ITERATION =            4; ///< for entire CU in bilateral mode, maximum number of refinement loops
#else
static constexpr int    BDMVR_INTME_MAX_NUM_SEARCH_ITERATION =           26; ///< for entire CU in bilateral mode, maximum number of refinement loops
#endif
static const int        BDMVR_BUF_STRIDE                     = MAX_CU_SIZE + (BDMVR_INTME_RANGE << 1) + (BDMVR_SIMD_IF_FACTOR - 2);
static const int        BDMVR_CENTER_POSITION                = BDMVR_INTME_RANGE * BDMVR_BUF_STRIDE + BDMVR_INTME_RANGE;
static const int        BM_MRG_MAX_NUM_CANDS                 = 6; ///< maximum number of BM merge candidates (note: should be at most equal to MRG_MAX_NUM_CANDS)
static const int        BM_MRG_SUB_PU_INT_MAX_SRCH_ROUND     = 3;
static constexpr int    DECODER_SIDE_MV_WEIGHT               =            4; ///< lambda for decoder-side derived MVs
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
static constexpr int    TM_TPL_MAX_SIZE =                               4; ///< maximum template size for template matching
static constexpr int    TM_TPL_SIZE =        std::min(TM_TPL_MAX_SIZE, 4); ///< default template size for template matching
static constexpr int    TM_MAX_SRCH_RANGE =                             8; ///< maximum search range (in pixel) of TM refinement
static constexpr int    TM_SEARCH_RANGE =  std::min(TM_MAX_SRCH_RANGE, 8); ///< default search range (in pixel) of TM refinement
static constexpr int    TM_MAX_NUM_OF_ITERATIONS =                    375; ///< maximum number of refinement loops for entire CU in template mode
static constexpr int    TM_MV_COST_LAMBDA_LOG2 =                        2; ///< log2-scaled lambda for template matching derived MVs

static constexpr int    TM_MIN_CU_SIZE_FOR_ALT_WEIGHTED_COST =          8; ///< minimal CU size (both width and height) to use alternative weight to compute template matching cost
static constexpr int    TM_LOG2_BASE_WEIGHT =                           5; ///< base weight of weighted template matching in log2 scale
static constexpr int    TM_DISTANCE_WEIGHTS[][4] = { { 0, 1, 2, 3 }, { 1, 2, 3, 3 } }; ///< far to near
static constexpr int    TM_SPATIAL_WEIGHTS [][4] = { { 2, 2, 2, 2 }, { 0, 1, 1, 2 } }; ///< "left to right for above template" or "top to bottom for left template"
#endif
#if INTER_LIC
static constexpr int  LIC_MIN_CU_PIXELS                      = 32; ///< smallest CU size (in terms of number of luma samples) of LIC
static const double LIC_AMVP_SKIP_TH                         = 1.2; ///< Given a IMV mode, LIC is not tested if RD cost of non-LIC IMV AMVP mode is 1.2x worse than the current best RD cost
static const double INTER_LIC_M0182_FAST_TH                  = 0.10;
static constexpr int  NUM_LIC_ITERATION                      = 3;
static constexpr int AFF_MRG_MAX_NUM_CANDS_OPPOSITELIC           = 8;
static constexpr int REG_MRG_MAX_NUM_CANDS_OPPOSITELIC           = 5;
#if JVET_AG0276_NLIC
static constexpr int ALT_MRG_MAX_NUM_CANDS                       = 8;
static constexpr int ALT_AFF_MRG_MAX_NUM_CANDS                   = 6;
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
static const int LIC_INHERIT_ALT_MRG_MAX_NUM_CANDS           = 8;
#endif
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
static constexpr int LIC_SHIFT                               = 5;
static constexpr int LIC_REG_SHIFT                           = 7;
static constexpr int LIC_SHIFT_DIFF                          = 12;
static constexpr int  LIC_BASE_SCALE                         = 1 << LIC_SHIFT;
#endif
static constexpr double AMAXBT_TH32 =                                  15.0;
static constexpr double AMAXBT_TH64 =                                  30.0;
#if CTU_256
static constexpr double AMAXBT_TH128 =                                 60.0;
#endif

#if IBC_ARMC_TM || IBC_LIST_MODIFY || JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
static constexpr int ARMC_MERGE_TEMPLATE_SIZE =                         1;
static constexpr int ADAPTIVE_IBC_SUB_GROUP_SIZE =                     6;
#endif
#if MERGE_RDO_SPEED_UP 
static const double MERGE_RD_COST_FACTOR      =                     1.3;
#endif
#if ADAPT_SKIP_INTRA
static const int INTRA_CHECK_NBOR_BLK_SIZE_TH   =                1024;
static const int INTRA_CHECK_BLK_SIZE_TH   =                     256;
#endif
static constexpr int FAST_METHOD_TT_ENC_SPEEDUP = 0x0001;  ///< Embedding flag, which, if false, de-activates all the following ABT_ENC_SPEEDUP_* modes
static constexpr int FAST_METHOD_HOR_XOR_VER = 0x0002;
static constexpr int FAST_METHOD_ENC_SPEEDUP_BT_BASED = 0x0004;
static constexpr int FAST_METHOD_TT_ENC_SPEEDUP_BSLICE = 0x0008;
static constexpr int FAST_METHOD_TT_ENC_SPEEDUP_ISLICE = 0x0010;

// need to know for static memory allocation
static constexpr int MAX_DELTA_QP   =                                   7;      ///< maximum supported delta QP value
static constexpr int MAX_TESTED_QPs =   ( 1 + 1 + ( MAX_DELTA_QP << 1 ) );      ///< dqp=0 +- max_delta_qp + lossless mode

static constexpr int COM16_C806_TRANS_PREC =                            0;

#if IF_12TAP
static const int NTAPS_LUMA_12TAP = 12; ///< Number of taps for luma
static constexpr int NTAPS_CHROMA_6TAP = 6;   // 6-tap chroma
#endif
static const int NTAPS_LUMA = 8; ///< Number of taps for luma
static constexpr int NTAPS_LUMA_AFFINE   = 6;   // Number of taps for luma affine
static constexpr int NTAPS_CHROMA        = 4;   // Number of taps for chroma
static constexpr int NTAPS_CHROMA_AFFINE = 4;   // Number of taps for chroma affine
static constexpr int NTAPS_BILINEAR      = 2;   // Number of taps for bilinear filter
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
static constexpr int NTAPS_LUMA_IBC      = 8;   ///< Number of taps for IBC luma filter
#endif
static constexpr int MAX_FILTER_SIZE     = NTAPS_LUMA > NTAPS_CHROMA ? NTAPS_LUMA : NTAPS_CHROMA;

static constexpr int MAX_LADF_INTERVALS       =                         5; /// max number of luma adaptive deblocking filter qp offset intervals

static constexpr int MAX_RPR_SWITCHING_ORDER_LIST_SIZE =               32; /// max number of pre-defined RPR switching segments
#if INTER_RM_SIZE_CONSTRAINTS
static constexpr int ATMVP_SUB_BLOCK_SIZE =                             2; ///< sub-block size for ATMVP
#else
static constexpr int ATMVP_SUB_BLOCK_SIZE =                             3; ///< sub-block size for ATMVP
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
static constexpr int AMVP_SBTMVP_NUM_DIR =                              4;
static constexpr int AMVP_SBTMVP_NUM_OFFSET =                           3;
#endif
#if GPM_BASE_CHANGE && NON_ADJACENT_MRG_CAND
static constexpr int GEO_MAX_NUM_UNI_CANDS =                           15;
#else
static constexpr int GEO_MAX_NUM_UNI_CANDS =                            6;
#endif
#if GPM_EXTENSION || JVET_AC0112_IBC_GPM
static constexpr int GEO_MAX_NUM_INTRA_CANDS    = 3;
static constexpr int GEO_NUM_INTRA_RDO_BUFFER   = 23;
static constexpr int GEO_MAX_NUM_CANDS          = (GEO_MAX_NUM_UNI_CANDS + GEO_MAX_NUM_INTRA_CANDS) * ( (GEO_MAX_NUM_UNI_CANDS + GEO_MAX_NUM_INTRA_CANDS) - 1 );
#else
static constexpr int GEO_MAX_NUM_CANDS = GEO_MAX_NUM_UNI_CANDS * (GEO_MAX_NUM_UNI_CANDS - 1);
#endif
#if GPM_EXTENSION
static constexpr int GEO_MAX_NUM_UNI_AFF_CANDS     = 11;
static constexpr int GEO_MAX_ALL_INTER_UNI_CANDS   = GEO_MAX_NUM_UNI_CANDS + GEO_MAX_NUM_UNI_AFF_CANDS;

static constexpr int GPM_MMVD_REFINE_STEP          = 8;
static constexpr int GPM_MMVD_REFINE_DIRECTION     = 4;
static constexpr int GPM_MMVD_MAX_REFINE_NUM       = (GPM_MMVD_REFINE_STEP * GPM_MMVD_REFINE_DIRECTION);

static constexpr int GPM_EXT_MMVD_REFINE_STEP      = 9;
static constexpr int GPM_EXT_MMVD_REFINE_DIRECTION = 8;
static constexpr int GPM_EXT_MMVD_MAX_REFINE_NUM   = (GPM_EXT_MMVD_REFINE_STEP * GPM_EXT_MMVD_REFINE_DIRECTION);

static constexpr int GPM_MMVD_MAX_CAND_NUM         = (GEO_MAX_NUM_UNI_CANDS * GPM_EXT_MMVD_MAX_REFINE_NUM);
static constexpr uint8_t BASE_CAND_ENC_TO_EVAL     = 4;

static constexpr int GPM_BLENDING_SIZE_THRESHOLD   = 32;
#endif
static constexpr int GEO_MIN_CU_LOG2 =                                  3;
static constexpr int GEO_MAX_CU_LOG2 =                                  6;
static constexpr int GEO_MIN_CU_SIZE =               1 << GEO_MIN_CU_LOG2;
static constexpr int GEO_MAX_CU_SIZE =               1 << GEO_MAX_CU_LOG2;
static constexpr int GEO_NUM_CU_SIZE = ( GEO_MAX_CU_LOG2 - GEO_MIN_CU_LOG2 ) + 1;
static constexpr int GEO_NUM_PARTITION_MODE =                          64;

static constexpr int GEO_LOG2_NUM_ANGLES    = 5;
static constexpr int GEO_NUM_ANGLES         = 1 << GEO_LOG2_NUM_ANGLES;
static constexpr int GEO_LOG2_NUM_DISTANCES = 2;
static constexpr int GEO_NUM_DISTANCES      = 1 << GEO_LOG2_NUM_DISTANCES;

#if JVET_AJ0107_GPM_SHAPE_ADAPT
static constexpr int GEO_NUM_CU_SHAPES            =   7;
static constexpr int GEO_SQUARE_IDX               =   3; // Index to use for square blocks or when not using GPM shape adaptive
static constexpr int GEO_TOTAL_NUM_PARTITION_MODE = 112;
static constexpr int GEO_NUM_PRESTORED_MASK       =   9;
#else
static constexpr int GEO_NUM_PRESTORED_MASK =                           6;
#endif
static constexpr int GEO_WEIGHT_MASK_SIZE = 3 * (GEO_MAX_CU_SIZE >> 3) * 2 + GEO_MAX_CU_SIZE;
static constexpr int GEO_MV_MASK_SIZE =         GEO_WEIGHT_MASK_SIZE >> 2;
#if GPM_EXTENSION
static constexpr int GEO_MAX_TRY_WEIGHTED_SAD = 110;
#else
static constexpr int GEO_MAX_TRY_WEIGHTED_SAD = 70;
#endif
#if GPM_BASE_CHANGE
static constexpr int GEO_ENC_MAX_CAND_PER_PART = 6;
static constexpr int GEO_MAX_TRY_WEIGHTED_SATD = 16;
#else
static constexpr int GEO_MAX_TRY_WEIGHTED_SATD = 8;
#endif
#if SGPM
static const int GEO_MIN_CU_LOG2_EX = 2;
static const int GEO_MAX_CU_LOG2_EX = 6;
static const int GEO_MIN_CU_SIZE_EX = 1 << GEO_MIN_CU_LOG2_EX;
static const int GEO_MAX_CU_SIZE_EX = 1 << GEO_MAX_CU_LOG2_EX;
static const int GEO_NUM_CU_SIZE_EX = (GEO_MAX_CU_LOG2_EX - GEO_MIN_CU_LOG2_EX) + 1;

static const int SGPM_MIN_PIX = 32;
static const int SGPM_NUM_MPM = 3;
static const int SGPM_TEMPLATE_SIZE = 1;
static const int SGPM_TOTAL_NUM_PARTITIONS = 26;

static const int GEO_MODE_SEL_TM_SIZE = 1;
static const int GEO_TM_ADDED_WEIGHT_MASK_SIZE = GEO_MODE_SEL_TM_SIZE;
static const int GEO_WEIGHT_MASK_SIZE_EXT = GEO_WEIGHT_MASK_SIZE + GEO_TM_ADDED_WEIGHT_MASK_SIZE * 2;

#define GET_SGPM_BLD_IDX(a, b)                                                                                           \
  (std::min(a, b) <= 4 ? 1 : std::min(a, b) <= 8 ? 2 : std::min(a, b) <= 16 ? 3 : std::min(a, b) <= 32 ? 4 : 5)
#endif

#if SGPM || GPM_EXTENSION
static constexpr int    GEO_BLENDING_NUM       = 5;
static constexpr int8_t GEO_BLEND_DEFAULT      = 2;
static constexpr int    TOTAL_GEO_BLENDING_NUM = 6;
#endif

#if CIIP_EXTENSION && TIMD
static const int CIIP_MAX_SIZE =                                       1024; ///< maximum CU size for using CIIP TIMD
#endif

#if TU_256
static constexpr int SBT_MAX_SIZE =                                    MAX_TB_SIZEY; ///< maximum CU size for using SBT
#else
static constexpr int SBT_MAX_SIZE =                                    64; ///< maximum CU size for using SBT
#endif
static constexpr int SBT_NUM_SL =                                      10; ///< maximum number of historical PU decision saved for a CU
static constexpr int SBT_NUM_RDO =                                      2; ///< maximum number of SBT mode tried for a PU
#if JVET_AJ0260_SBT_CORNER_MODE
static const int SBT_QUAD_MIN_BLOCK_SIZE =                              8; ///< min block size for quad SBT partition
static const int SBT_QUARTER_MIN_BLOCK_SIZE =                          16; ///< min block size for quarter SBT partition
#endif

#if JVET_AI0050_SBT_LFNST
static constexpr int NUM_SBT_LFNST_RDO = 2;
#endif
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
static constexpr int NUM_INTER_CU_INFO_SAVE =                           8; ///< maximum number of inter cu information saved for fast algorithm
static constexpr int LDT_MODE_TYPE_INHERIT =                            0; ///< No need to signal mode_constraint_flag, and the modeType of the region is inherited from its parent node
static constexpr int LDT_MODE_TYPE_INFER =                              1; ///< No need to signal mode_constraint_flag, and the modeType of the region is inferred as MODE_TYPE_INTRA
static constexpr int LDT_MODE_TYPE_SIGNAL =                             2; ///< Need to signal mode_constraint_flag, and the modeType of the region is determined by the flag
#endif
static constexpr int IBC_MAX_CU_SIZE                      = 64;
static constexpr int IBC_MAX_CAND_SIZE = 16; // max block size for ibc search
static constexpr int IBC_NUM_CANDIDATES = 64; ///< Maximum number of candidates to store/test
static constexpr int CHROMA_REFINEMENT_CANDIDATES = 8; /// 8 candidates BV to choose from
static constexpr int IBC_FAST_METHOD_NOINTRA_IBCCBF0 = 0x01;
static constexpr int IBC_FAST_METHOD_BUFFERBV = 0X02;
static constexpr int IBC_FAST_METHOD_ADAPTIVE_SEARCHRANGE = 0X04;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS || JVET_AE0169_BIPREDICTIVE_IBC
static constexpr int IBC_ENC_MAX_PRED_BUFFER_SZ =    MRG_MAX_NUM_CANDS * 2;
static constexpr int IBC_FAST_METHOD_NONSCC =                         0X08;
static constexpr int IBC_NONSCC_ENC_RD_NZ_COUNT =                        3;
static constexpr int IBC_SEARCH_RANGE =                                 32;
static constexpr int IBC_SUBPEL_AMVR_MODE_FOR_ZERO_MVD =           IMV_OFF;
#endif

#if JVET_AA0061_IBC_MBVD
static constexpr int IBC_MBVD_BASE_NUM =                                 5;
static constexpr int IBC_MBVD_STEP_NUM =                                20; // number of distance offsets
static constexpr int IBC_MBVD_OFFSET_DIR =                               4; // (+, 0); (-, 0); (0, +); (0, -);
static constexpr int IBC_MBVD_MAX_REFINE_NUM = IBC_MBVD_STEP_NUM * IBC_MBVD_OFFSET_DIR; ///< max number of candidates from a base candidate
static constexpr int IBC_MBVD_NUM = IBC_MBVD_BASE_NUM * IBC_MBVD_MAX_REFINE_NUM;        ///< total number of IBC mbvd candidates
static constexpr int IBC_MBVD_SIZE_ENC =                                 8;
static constexpr int ADAPTIVE_SUB_GROUP_SIZE_IBC_MBVD = IBC_MBVD_MAX_REFINE_NUM;
#if JVET_AE0169_BIPREDICTIVE_IBC
static constexpr int IBC_MBVD_NUM_BI_CANDIDATES =                       10;
#endif
#endif

#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM  || MULTI_HYP_PRED
static constexpr int IBC_GPM_MAX_NUM_UNI_CANDS =                        15;
#endif
#if JVET_AC0112_IBC_CIIP
static constexpr int IBC_CIIP_MAX_NUM_INTRA_CANDS =                      2;
#endif
#if JVET_AC0112_IBC_CIIP || JVET_AC0112_IBC_GPM || MULTI_HYP_PRED
static constexpr int GEO_NUM_RDO_BUFFER =   IBC_GPM_MAX_NUM_UNI_CANDS + 67;
#endif
#if JVET_AC0112_IBC_GPM
static constexpr int IBC_GPM_MAX_NUM_INTRA_CANDS =                       3;
static constexpr int IBC_GPM_MAX_TRY_WEIGHTED_SAD =                     36;
static constexpr int IBC_GPM_MAX_TRY_WEIGHTED_SATD =                    20;
static constexpr int IBC_GPM_MAX_SPLIT_DIR_FIRST_SET_NUM =               8;
static constexpr int IBC_GPM_MAX_SPLIT_DIR_SECOND_SET_NUM =             40;
static constexpr int IBC_GPM_NUM_BLENDING =                              1; // 1 or 5
#endif
static constexpr int MV_EXPONENT_BITCOUNT    = 4;
static constexpr int MV_MANTISSA_BITCOUNT    = 6;
static constexpr int MV_MANTISSA_UPPER_LIMIT = ((1 << (MV_MANTISSA_BITCOUNT - 1)) - 1);
static constexpr int MV_MANTISSA_LIMIT       = (1 << (MV_MANTISSA_BITCOUNT - 1));
static constexpr int MV_EXPONENT_MASK        = ((1 << MV_EXPONENT_BITCOUNT) - 1);

static constexpr int MV_BITS = 18;
static constexpr int MV_MAX  = (1 << (MV_BITS - 1)) - 1;
static constexpr int MV_MIN  = -(1 << (MV_BITS - 1));
static constexpr int MVD_MAX = MV_MAX;
static constexpr int MVD_MIN = MV_MIN;

static constexpr int PIC_ANALYZE_CW_BINS =                           32;
static constexpr int PIC_CODE_CW_BINS =                              16;
static constexpr int LMCS_SEG_NUM =                                  32;
static constexpr int FP_PREC =                                       11;
static constexpr int CSCALE_FP_PREC =                                11;
static constexpr int LOG2_PALETTE_CG_SIZE =                           4;
static constexpr int RUN_IDX_THRE =                                   4;
static constexpr int MAX_CU_BLKSIZE_PLT =                            64;
static constexpr int NUM_TRELLIS_STATE =                              3;
static constexpr double ENC_CHROMA_WEIGHTING =                      0.8;
static constexpr int MAXPLTPREDSIZE = 63;
static constexpr int MAXPLTSIZE = 31;
static constexpr int MAXPLTPREDSIZE_DUALTREE = 31;
static constexpr int MAXPLTSIZE_DUALTREE = 15;
static constexpr double PLT_CHROMA_WEIGHTING =                      0.8;
static constexpr int PLT_ENCBITDEPTH = 8;
static constexpr int PLT_FAST_RATIO = 100;
#if RExt__DECODER_DEBUG_TOOL_MAX_FRAME_STATS
static constexpr int  EPBIN_WEIGHT_FACTOR =                           4;
#endif
static constexpr int ENC_PPS_ID_RPR =                                 3;
static constexpr int ENC_PPS_ID_RPR2 = 5;
static constexpr int ENC_PPS_ID_RPR3 = 7;
static constexpr int NUM_RPR_PPS = 8;
static constexpr int RPR_PPS_ID[NUM_RPR_PPS] = { 0, ENC_PPS_ID_RPR3, ENC_PPS_ID_RPR2, ENC_PPS_ID_RPR, ENC_PPS_ID_RPR3+1, ENC_PPS_ID_RPR2+1, ENC_PPS_ID_RPR+1, 1 };

static constexpr int MAX_SCALING_RATIO =                              2;  // max downsampling ratio for RPR
static constexpr ScalingRatio SCALE_1X = { 1 << ScalingRatio::BITS, 1 << ScalingRatio::BITS };   // scale ratio 1x

static constexpr int DELTA_QP_ACT[4] =                  { -5, 1, 3, 1 };
static constexpr int MAX_TSRC_RICE =                                  8;  ///<Maximum supported TSRC Rice parameter
static constexpr int MIN_TSRC_RICE =                                  1;  ///<Minimum supported TSRC Rice parameter
static constexpr int MAX_CTI_LUT_SIZE =                              64;  ///<Maximum colour transform LUT size for CTI SEI
static constexpr int MAX_NUM_INTENSITIES =                          256;  ///<Maximum number of intensity intervals supported in FGC SEI
static constexpr int MAX_NUM_MODEL_VALUES =                           6;  ///<Maximum number of model values supported in FGC SEI
static constexpr int MAX_ALLOWED_MODEL_VALUES =                       3;
static constexpr int MAX_ALLOWED_COMP_MODEL_PAIRS =                  10;
static constexpr int MAX_STANDARD_DEVIATION =                       255;  // for 8-bit format; for higher bit depths, internal scaling is performed
static constexpr int DATA_BASE_SIZE =                                64;
static constexpr int BLK_8 =                                          8;
static constexpr int BLK_16 =                                        16;
static constexpr int BLK_32 =                                        32;
static constexpr int BIT_DEPTH_8 =                                    8;

static constexpr int MSE_WEIGHT_FRAC_BITS = 16;
static constexpr int MSE_WEIGHT_ONE       = 1 << MSE_WEIGHT_FRAC_BITS;

static constexpr int CBF_MASK_CB   = 2;
static constexpr int CBF_MASK_CR   = 1;
static constexpr int CBF_MASK_CBCR = CBF_MASK_CB | CBF_MASK_CR;
#if SIGN_PREDICTION
static const int SIGN_PRED_MAX_NUM =                                  8;
static const int SIGN_PRED_MAX_BS =                                 128;   ///< not configurable
static const int SIGN_PRED_MAX_BS_INTRA =                            32;
static const int SIGN_PRED_MAX_BS_INTER =                           128;
#if JVET_Y0141_SIGN_PRED_IMPROVE
static const int SIGN_PRED_FREQ_RANGE =                              32;   ///< not configurable
static const int SIGN_PRED_FREQ_RANGE_LFNST =                         4;   ///< not configurable
static const int SIGN_PRED_NUM_PRED_SIGN_LFNST =                      4;
#else
static const int SIGN_PRED_FREQ_RANGE =                               4;   ///< not configurable
#endif
static const int SIGN_PRED_RESIDUAL_BITS =                            8;   ///< not configurable
#endif
#if MULTI_HYP_PRED
static constexpr auto MULTI_HYP_PRED_MAX_CANDS = 4;
static constexpr auto MULTI_HYP_PRED_NUM_WEIGHTS = 2;
static constexpr auto MULTI_HYP_PRED_WEIGHT_BITS = 3;
static constexpr auto MULTI_HYP_PRED_SEARCH_RANGE = 16;
static constexpr auto MULTI_HYP_PRED_RESTRICT_BLOCK_SIZE =          64; // disable multi-hyp for all blocks <= this number
static constexpr auto MULTI_HYP_PRED_RESTRICT_MIN_WH =               8;
#endif
#if NON_ADJACENT_MRG_CAND || ENABLE_OBMC
static const auto NADISTANCE_LEVEL = 4;
#endif
#if JVET_Z0135_TEMP_CABAC || JVET_Z0135_WIN_WEIGHT
static const int TEMP_CABAC_BUFFER_SIZE = 5;
static const int ADJUSTMENT_RANGE = 7;
#endif

#if JVET_AC0105_DIRECTIONAL_PLANAR
static const int PL_HOR_IDX =                                       299; ///< index for planar hor mode
static const int PL_VER_IDX =                                       399; ///< index for planar ver  mode
#endif
#if SGPM
static const int SGPM_IDX =                                         499;   ///< index for SGPM mode
#endif
#if TMRL
static const int TMRL_TPL_SIZE =                                    1;
static const int MRL_LIST_SIZE =                                   20;
static const int MRL_IDX_RICE_CODE_DIVISOR =                        4;
static const int TMRL_MPM_SIZE =                                   10;
static const int TMRL_MODECOST =     NUM_LUMA_MODE * MAX_REF_LINE_IDX;
static const int EXT_REF_LINE_IDX[] =              { 1, 3, 5, 7, 12 };
#if TMRL_CHROMA
static const int CHROMA_TMRL_LIST_SIZE = 6;
static const int CHROMA_TMRL_MPM_SIZE = 8;
static const int MAX_CHROMA_MRL_IDX = 3;
static const int CHROMA_MULTI_REF_LINE_IDX[MAX_CHROMA_MRL_IDX] = { 1, 3, 5 };
#endif
#endif
#if DIMD || JVET_AH0136_CHROMA_REORDERING
static const int DIMD_IDX =                                          99; ///< index for intra DIMD mode
static const int OBIC_IDX =                                DIMD_IDX + 1; ///< index for OBIC mode
static const int DIMD_FUSION_NUM =                                    8;
static const int DIMD_FUSION_NUM_SMALL =                              6;
static const int MAX_DIMD_TEMPLATE_SIZE =                            12;
static const int MAX_DIMD_TEMPLATE_SIZE_SMALL =                       8;
static const int DIMD_MAX_AMP =                                    1700;
static const int OBIC_FUSION_NUM =                                    6; ///< Number of blended modes
static const uint32_t DIMD_SMALL_BLOCK_THR =                         32; ///< maximum area of a block to which 2x2 DIMD edge operator is applied
#endif
#if DIMD || TIMD
static const size_t MAX_ADJACENT_CU =                                 7; ///< Number of adjacent CUs
static const size_t MAX_NONADJACENT_CU =                             42; ///< Number of non adjacent CUs
static const size_t MAX_CU_MAP  =  MAX_ADJACENT_CU + MAX_NONADJACENT_CU; ///< Number of adjacent plus non adjacent CUs
#endif
#if JVET_AK0059_MDIP
static const int MDIP_IDX       =                                   300;
#endif

#if ENABLE_OBMC
static const unsigned int defaultWeight[2][4] = { {27, 16, 6, 0}, {27, 0, 0, 0} };
static const int16_t currWeights[2][2][2][2][16] =
{
  {
    {
      { { 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, 128, },
        { 128, 122, 112, 101, 128, 122, 112, 101, 128, 122, 112, 101, 128, 122, 112, 101, }, },
      { { 128, 128, 128, 128, 122, 122, 122, 122, 112, 112, 112, 112, 101, 101, 101, 101, },
        { 128, 122, 112, 101, 122, 116, 106,  95, 112, 106,  96,  85, 101,  95,  85,  74, }, },
    },
    {
      { { 101, 112, 122, 128, 101, 112, 122, 128, 101, 112, 122, 128, 101, 112, 122, 128, },
        { 101, 106, 106, 101, 101, 106, 106, 101, 101, 106, 106, 101, 101, 106, 106, 101, }, },
      { { 101, 112, 122, 128, 95, 106, 116, 122, 85,  96, 106, 112, 74,  85,  95, 101, },
        { 101, 106, 106, 101, 95, 100, 100,  95, 85,  90,  90,  85, 74,  79,  79,  74, }, },
    },
  },
  {
    {
      { { 101, 101, 101, 101, 112, 112, 112, 112, 122, 122, 122, 122, 128, 128, 128, 128, },
        { 101,  95,  85,  74, 112, 106,  96,  85, 122, 116, 106,  95, 128, 122, 112, 101, }, },
      { { 101, 101, 101, 101, 106, 106, 106, 106, 106, 106, 106, 106, 101, 101, 101, 101, },
        { 101,  95,  85,  74, 106, 100,  90,  79, 106, 100,  90,  79, 101,  95,  85,  74, }, },
    },
    {
      { { 74,  85,  95, 101, 85,  96, 106, 112, 95, 106, 116, 122, 101, 112, 122, 128, },
        { 74,  79,  79,  74, 85,  90,  90,  85, 95, 100, 100,  95, 101, 106, 106, 101, }, },
      { { 74,  85,  95, 101, 79,  90, 100, 106, 79,  90, 100, 106, 74,  85,  95, 101, },
        { 74,  79,  79,  74, 79,  84,  84,  79, 79,  84,  84,  79, 74,  79,  79,  74, }, },
    },
  },
};

static const int16_t neigWeights[5][16] =
{
  {  0,   0,   0,   0,  0,   0,   0,   0,   0,   0,   0,   0,  0,   0,   0,   0, }, // unavailable
  { 27,  27,  27,  27, 16,  16,  16,  16,   6,   6,   6,   6,  0,   0,   0,   0, }, // above
  { 27,  16,   6,   0, 27,  16,   6,   0,  27,  16,   6,   0, 27,  16,   6,   0, }, // left
  {  0,   0,   0,   0,  6,   6,   6,   6,  16,  16,  16,  16, 27,  27,  27,  27, }, // below
  {  0,   6,  16,  27,  0,   6,  16,  27,   0,   6,  16,  27,  0,   6,  16,  27, }, // right
};

static const int16_t weightsChroma[2] = { 0 , 27 };


#if OBMC_MVD_BASED_SPEED_UP
static const int OBMC_MVD_THR_UNI_MIN_LOW    = 4;
static const int OBMC_MVD_THR_UNI_MIN_MEDIUM = 8;
static const int OBMC_MVD_THR_UNI_MIN_HIGH   = 12;
#endif

#endif

#if JVET_AA0096_MC_BOUNDARY_PADDING
static const int MC_PAD_SIZE = 16;
static const int PAD_MORE_TL = 1;
#endif

#if JVET_AA0096_MC_BOUNDARY_PADDING || ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
static const int EXT_PICTURE_SIZE = PIC_MARGIN
#if JVET_AA0096_MC_BOUNDARY_PADDING
                                  + MC_PAD_SIZE
#endif
#if ENABLE_INTER_TEMPLATE_MATCHING_FUNCTIONS
                                  + TM_TPL_MAX_SIZE + TM_MAX_SRCH_RANGE
#endif
                                  ;
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
static constexpr int IBC_BVD_PREDICTION_MAX_BIN_NUM =                4;
#endif

#if JVET_AD0188_CCP_MERGE
static const int MAX_CCP_CAND_LIST_SIZE = 12;
static const int MAX_NUM_HCCP_CANDS     = 6;
static const int NUM_CCP_PARAMS = CCCM_NO_SUB_NUM_PARAMS;
#endif
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
static const int MAX_CCP_CAND_LIST_INIT_SIZE = 15;
static const int MAX_NUM_DERIVED_CCP_ADJUST_CAND = 6;
#endif
#if JVET_AI0183_MVP_EXTENSION
static const int SCALE_FRAC_INTERNAL_PLUS_CU_LOG2 = MIN_CU_LOG2 + MV_FRACTIONAL_BITS_INTERNAL;
static const int SCALE_FRAC_INTERNAL_PLUS_CU_LOG2_OFFSET = 1 << (SCALE_FRAC_INTERNAL_PLUS_CU_LOG2 - 1);
static const int INTERSECTING_MV_MAX_NR = 4;
static const int INTERSECTING_MV_MAX_REF_IDX_NR = 4;
static const int INTERSECTING_MV_PU_GET_ICT_MAX_DIM_NR = 8;
#endif

// ====================================================================================================================
// SEI and related constants
// ====================================================================================================================

static const uint32_t MAX_NNPFA_ID =                               0xfffffffe; // Maximum supported nnpfa_id
static const uint32_t MAX_NNPFC_ID =                               0xfffffffe; // Maximum supported nnpfc_id
static constexpr double SII_PF_W2 =                                       0.6; // weight for current picture
static constexpr double SII_PF_W1 =                                       0.4; // weight for previous picture , it must be equal to 1.0 - SII_PF_W2
static const uint32_t MAX_GFV_ID =                                 0xfffffffe; // Maximum supported GFV_id
// ====================================================================================================================
// Macro functions
// ====================================================================================================================

struct ClpRng
{
  int min {0};
  int max {0};
  int bd  {0};
  int n   {0};
};

struct ClpRngs
{
  ClpRng comp[MAX_NUM_COMPONENT]; ///< the bit depth as indicated in the SPS
};

template <typename T> inline T Clip3 (const T minVal, const T maxVal, const T a) { return std::min<T> (std::max<T> (minVal, a) , maxVal); }  ///< general min/max clip
template <typename T> inline T ClipBD( const T x, const int bitDepth ) { return Clip3( T( 0 ), T( ( 1 << bitDepth ) - 1 ), x ); }
template <typename T> inline T ClipPel (const T a, const ClpRng& clpRng)         { return std::min<T> (std::max<T> (clpRng.min, a) , clpRng.max); }  ///< clip reconstruction

template <typename T> inline void Check3( T minVal, T maxVal, T a)
{
  CHECK( ( a > maxVal ) || ( a < minVal ), "ERROR: Range check " << minVal << " >= " << a << " <= " << maxVal << " failed" );
}  ///< general min/max clip

template<typename T> inline constexpr int sgn(const T val)
{
  // return -1 for val < 0, 0 for val == 0, and 1 for val > 0
  return (T(0) < val ? 1 : 0) - (val < T(0) ? 1 : 0);
}

template<typename T> inline constexpr int sgn2(const T val)
{
  // return -1 for val < 0, and 1 for val >= 0
  return val >= T(0) ? 1 : -1;
}

template<typename T> inline T ScalePel(T val, const int16_t scale, const T maxVal)
{
  static_assert(sizeof(T) <= 2, "ScalePel() is not impemented for types wider than 2");
  val            = Clip3<T>(~maxVal, maxVal, val);
  const int sign = sgn2(val);
  int32_t   tmp  = sign >= 0 ? val : -(int32_t) val;   // remove sign
  tmp            = (tmp * scale + (1 << (CSCALE_FP_PREC - 1))) >> CSCALE_FP_PREC;
  tmp            = sign >= 0 ? tmp : -tmp;   // restore sign
  if (sizeof(T) == 2)                        // avoid overflow when storing data
  {
    return Clip3<int32_t>(std::numeric_limits<T>::min(), std::numeric_limits<T>::max(), tmp);
  }
  return tmp;
}

extern MsgLevel g_verbosity;

#include <stdarg.h>
inline void msg( MsgLevel level, const char* fmt, ... )
{
  if( g_verbosity >= level )
  {
    va_list args;
    va_start( args, fmt );
    vfprintf( level == ERROR ? stderr : stdout, fmt, args );
    va_end( args );
  }
}

template<typename T> bool isPowerOf2( const T val ) { return ( val & ( val - 1 ) ) == 0; }

constexpr size_t MEMORY_ALIGN_DEF_SIZE = 32;   // for use with avx2 (256 bit)
constexpr size_t CACHE_MEM_ALIGN_SIZE  = 1024;

#if JVET_J0090_MEMORY_BANDWITH_MEASURE
constexpr size_t MALLOC_ALIGN_SIZE = CACHE_MEM_ALIGN_SIZE;
#else
constexpr size_t MALLOC_ALIGN_SIZE = MEMORY_ALIGN_DEF_SIZE;
#endif

#if defined _MSC_VER || defined __MINGW64_VERSION_MAJOR
// Some compilers don't support std::aligned_alloc even though it is standardized
#define xMalloc(type, len) _aligned_malloc(sizeof(type) * (len), MEMORY_ALIGN_DEF_SIZE)
#define xFree(ptr) _aligned_free(ptr)
#else
template<typename T> inline void* alignedAllocAdjustSize(size_t len)
{
  // std::aligned_alloc requires that the size parameter is an integral multiple of the alignment
  const size_t numBytes = (sizeof(T) * len + MALLOC_ALIGN_SIZE - 1) & ~(MALLOC_ALIGN_SIZE - 1);
  return std::aligned_alloc(MALLOC_ALIGN_SIZE, numBytes);
}
#define xMalloc(type, len) alignedAllocAdjustSize<type>(len)
#define xFree(ptr) std::free(ptr)
#endif

#if defined(__GNUC__) && !defined(__clang__)
#    define GCC_VERSION_AT_LEAST(x,y) (__GNUC__ > x || __GNUC__ == x && __GNUC_MINOR__ >= y)
#else
#    define GCC_VERSION_AT_LEAST(x,y) 0
#endif

#ifdef __clang__
#    define CLANG_VERSION_AT_LEAST(x,y) (__clang_major__ > x || __clang_major__ == x && __clang_minor__ >= y)
#else
#    define CLANG_VERSION_AT_LEAST(x,y) 0
#endif

#ifdef __GNUC__
#    define ALWAYS_INLINE __attribute__((always_inline)) inline
#elif defined _MSC_VER
#    define ALWAYS_INLINE __forceinline
#else
#    define ALWAYS_INLINE
#endif

#if GREEN_METADATA_SEI_ENABLED
struct FeatureCounterStruct// Bit Stream Feature Analyzer structure containing all specific features
{
  int  width = -1;
  int  height = -1;
  int  bytes = -1;
  int  baseQP[64] = {  0  };
  int  isYUV400 = -1;
  int  isYUV420 = -1;
  int  isYUV422 = -1;
  int  isYUV444 = -1;
  int  is8bit = -1;
  int  is10bit = -1;
  int  is12bit = -1;
  int  iSlices = 0;
  int  bSlices = 0;
  int  pSlices = 0;
  
  int  intraBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaPlaBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaDcBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaHvdBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaHvBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaAngBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaPlaBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaDcBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaHvdBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaHvBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaAngBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaCrossCompBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraPDPCBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaPDPCBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaPDPCBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraMIPBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaMIPBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaMIPBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraSubPartitionsHorizontal[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaSubPartitionsHorizontal[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaSubPartitionsHorizontal[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraSubPartitionsVertical[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraLumaSubPartitionsVertical[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  intraChromaSubPartitionsVertical[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  IBCBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  IBCLumaBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  IBCChromaBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  // Inter-Features
  int  interBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interLumaBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interChromaBlockSizes[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  interInterBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interLumaInterBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interChromaInterBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  interSkipBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interLumaSkipBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interChromaSkipBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  interMergeBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interLumaMergeBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  interChromaMergeBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  affine[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineLuma[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineChroma[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  affineMerge[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineLumaMerge[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineChromaMerge[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  affineInter[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineLumaInter[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineChromaInter[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  affineSkip[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineLumaSkip[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  affineChromaSkip[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  geo[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  geoLuma[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  geoChroma[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int64_t  biPredPel = 0;
  int64_t  uniPredPel = 0;
  int64_t  fracPelHor = 0;
  int64_t  fracPelVer = 0;
  int64_t  fracPelBoth = 0;
  int64_t  copyCUPel = 0;
  int64_t  affineFracPelHor = 0;
  int64_t  affineFracPelVer = 0;
  int64_t  affineFracPelBoth = 0;
  int64_t  affineCopyCUPel = 0;
  int  dmvrBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  bdofBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  // Transform
  int  transformBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  transformLumaBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  transformChromaBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int  transformSkipBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  transformLumaSkipBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  int  transformChromaSkipBlocks[MAX_CU_DEPTH+1][MAX_CU_DEPTH+1] = { { 0 } };
  
  int64_t  transformLfnst4 = 0;
  int64_t  transformLfnst8 = 0;
  //Coefficent
  int64_t  nrOfCoeff = 0;
  int64_t  coeffG1 = 0;
  double   valueOfCoeff = 0;
  //In-Loop Filter
  int64_t  boundaryStrength[3] = { 0 };
  int64_t  boundaryStrengthPel[3] = { 0 };
  int64_t  saoLumaBO = 0;
  int64_t  saoLumaEO = 0;
  int64_t  saoChromaBO = 0;
  int64_t  saoChromaEO = 0;
  int64_t  saoLumaPels = 0;
  int64_t  saoChromaPels = 0;
  int64_t  alfLumaType7 = 0;
  int64_t  alfChromaType5 = 0;
  int64_t  alfLumaPels = 0;
  int64_t  alfChromaPels = 0;
  int64_t  ccalf           = 0;
  
  void resetBoundaryStrengths()
  {
    for (int i = 0; i < 3; i++)
    {
      boundaryStrength[i] = 0;
      boundaryStrengthPel[i] = 0;
    }
  }
  
  void addBoundaryStrengths(const FeatureCounterStruct &c)
  {
    for (int i = 0; i < 3; i++)
    {
      boundaryStrength[i] += c.boundaryStrength[i];
      boundaryStrengthPel[i] += c.boundaryStrengthPel[i];
    }
  }
  
  void resetSAO()
  {
    saoLumaBO = 0;
    saoLumaEO = 0;
    saoChromaBO = 0;
    saoChromaEO = 0;
    saoLumaPels = 0;
    saoChromaPels = 0;
  }
  
  void addSAO(const FeatureCounterStruct &c)
  {
    saoLumaBO += c.saoLumaBO;
    saoLumaEO += c.saoLumaEO;
    saoChromaBO += c.saoChromaBO;
    saoChromaEO += c.saoChromaEO;
    saoLumaPels += c.saoLumaPels;
    saoChromaPels += c.saoChromaPels;
  }
  
  void resetALF()
  {
    alfLumaType7   = 0;
    alfChromaType5 = 0;
    alfLumaPels = 0;
    alfChromaPels = 0;
    ccalf = 0;
  }
  
  void addALF(const FeatureCounterStruct &c)
  {
    alfLumaType7 += c.alfLumaType7;
    alfChromaType5 += c.alfChromaType5;
    alfLumaPels += c.alfLumaPels;
    alfChromaPels += c.alfChromaPels;
    ccalf += c.ccalf;
  }
};
#endif


#if ENABLE_SIMD_OPT
#ifdef TARGET_SIMD_X86
typedef enum{
  SCALAR = 0,
  SSE41,
  SSE42,
  AVX,
  AVX2,
  AVX512
} X86_VEXT;

X86_VEXT read_x86_extension_flags(const std::string &extStrId = std::string());
const char* read_x86_extension(const std::string &extStrId);
#endif //TARGET_SIMD_X86
#endif //ENABLE_SIMD_OPT

template <typename ValueType> inline ValueType leftShift       (const ValueType value, const int shift) { return (shift >= 0) ? ( value                                  << shift) : ( value                                   >> -shift); }
template <typename ValueType> inline ValueType rightShift      (const ValueType value, const int shift) { return (shift >= 0) ? ( value                                  >> shift) : ( value                                   << -shift); }
template <typename ValueType> inline ValueType leftShift_round (const ValueType value, const int shift) { return (shift >= 0) ? ( value                                  << shift) : ((value + (ValueType(1) << (-shift - 1))) >> -shift); }
template <typename ValueType> inline ValueType rightShift_round(const ValueType value, const int shift) { return (shift > 0) ? ((value + (ValueType(1) << (shift - 1))) >> shift) : ( value                                   << -shift); }

constexpr static inline int floorLog2(uint32_t x)
{
  if (x == 0)
  {
    // note: ceilLog2() expects -1 as return value
    return -1;
  }
#ifdef __GNUC__
  return 31 - __builtin_clz(x);
#else
#ifdef _MSC_VER
  unsigned long r = 0;
  _BitScanReverse(&r, x);
  return r;
#else
  int result = 0;
  if (x & 0xffff0000)
  {
    x >>= 16;
    result += 16;
  }
  if (x & 0xff00)
  {
    x >>= 8;
    result += 8;
  }
  if (x & 0xf0)
  {
    x >>= 4;
    result += 4;
  }
  if (x & 0xc)
  {
    x >>= 2;
    result += 2;
  }
  if (x & 0x2)
  {
    x >>= 1;
    result += 1;
  }
  return result;
#endif
#endif
}

#if MULTI_PASS_DMVR_EXTENSION || CONVO_CROSS_COMP_MODEL || JVET_AJ0237_INTERNAL_12BIT
static inline int floorLog2Uint64(uint64_t x)
{
  if (x == 0)
  {
    // note: ceilLog2() expects -1 as return value
    return -1;
  }
  int result = 0;
  if (x & 0xffffffff00000000)
  {
    x >>= 32;
    result += 32;
  }
  if (x & 0xffff0000)
  {
    x >>= 16;
    result += 16;
  }
  if (x & 0xff00)
  {
    x >>= 8;
    result += 8;
  }
  if (x & 0xf0)
  {
    x >>= 4;
    result += 4;
  }
  if (x & 0xc)
  {
    x >>= 2;
    result += 2;
  }
  if (x & 0x2)
  {
    x >>= 1;
    result += 1;
  }
  return result;
}
#endif

constexpr static inline int ceilLog2(uint32_t x)
{
  return (x==0) ? -1 : floorLog2(x - 1) + 1;
}
#if INTER_LIC || JVET_AC0112_IBC_LIC
static inline int getMSB(unsigned x)
{
  int msb = 0, bits = (sizeof(int) << 3), y = 1;
  while (x > 1u)
  {
    bits >>= 1;
    y = x >> bits;
    if (y)
    {
      x = y;
      msb += bits;
    }
  }
  msb += y;
  return msb;
}
#endif
template<class T> inline void free(std::vector<T>& v)
{
  // deallocate the memory used by vector data by swapping the vector with an empty one
  std::vector<T>().swap(v);
}

//CASE-BREAK for breakpoints
#if defined ( _MSC_VER ) && defined ( _DEBUG )
#define _CASE(_x) if(_x)
#define _BREAK while(0);
#define _AREA_AT(_a,_x,_y,_w,_h)  (_a.x==_x && _a.y==_y && _a.width==_w && _a.height==_h)
#define _AREA_CONTAINS(_a,_x,_y)  (_a.contains( Position{ _x, _y} ))
#define _UNIT_AREA_AT(_a,_x,_y,_w,_h) (_a.Y().x==_x && _a.Y().y==_y && _a.Y().width==_w && _a.Y().height==_h)
#else
#define _CASE(...)
#define _BREAK
#define _AREA_AT(...)
#define _AREA_CONTAINS(_a,_x,_y)
#define _UNIT_AREA_AT(_a,_x,_y,_w,_h)
#endif

static constexpr uint32_t CCALF_CANDS_COEFF_NR = 8;
static constexpr int CCALF_SMALL_TAB[CCALF_CANDS_COEFF_NR] = { 0, 1, 2, 4, 8, 16, 32, 64 };

#if TIMD || SGPM
struct TimdInfo
{
  // This struct is expected to have a valid copy constructor,
  // hence the use of C++ std::arrays instead of C-style arrays.
  std::array<int, TIMD_FUSION_NUM>    modes;
  std::array<int8_t, TIMD_FUSION_NUM> weights;
  std::array<bool,   TIMD_FUSION_NUM> checkWA;
  bool                                isBlended;
  std::array<TransType, 2>            trType;
#if SGPM
  std::array<int, 2>                  mHorVer;
#endif

  TimdInfo()
  {
    modes.fill(INVALID_TIMD_IDX);
    weights.fill(-1);
    checkWA.fill(true);
    isBlended = false;
    trType.fill(TransType::DCT2);
#if SGPM
    mHorVer.fill(INVALID_TIMD_IDX);
#endif
  }
};
#endif

#if RSGPM
struct AffineBlendingModel
{
  bool valid;
  int params[3];
  int shift;
  int offset;
  int min, max;

  void init()
  {
    valid = false;
    shift = 1;
    params[0] = 1 << (shift - 1);
    params[1] = 1 << (shift - 1);
    params[2] = 0;
  }

  AffineBlendingModel()
  {
    init();
  }

  AffineBlendingModel(const int s, const int _min, const int _max)
  {
    shift = s;
    params[0] = 1 << (shift - 1);
    params[1] = 1 << (shift - 1);
    params[2] = 0;
    min = _min;
    max = _max;
    valid = true;
  }
  void copy(const AffineBlendingModel& other)
  {
    if (other.valid)
    {
      *this = other;
    }
    else
    {
      init();
    }
  }

  int compute(const int x, const int y, bool bClip = true)
  {
    int weight = (params[0] * x + params[1] * y + params[2] + offset) >> shift;
    if (bClip)
    {
      return (weight > max ? max : (weight < min ? min : weight));
    }
    else
    {
      return weight;
    }
  }

  bool isSame(const AffineBlendingModel& other)
  {
    bool  bSame = true;

    bSame &= other.valid == valid;
    bSame &= other.params[0] == params[0];
    bSame &= other.params[1] == params[1];
    bSame &= other.params[2] == params[2];
    bSame &= other.shift == shift;
    bSame &= other.offset == offset;
    bSame &= other.min == min;
    bSame &= other.max == max;

    return bSame;
  }
};
#endif
#if !JVET_AG0152_SGPM_ITMP_IBC
struct SgpmInfo
{
  int splitDir;
  int mode0;
  int mode1;
#if RSGPM
  bool isRegression;
  AffineBlendingModel blendModel;
  SgpmInfo() : splitDir(0), mode0(0), mode1(0), isRegression(false), blendModel(AffineBlendingModel(5, 1, 31)) {}
  SgpmInfo(const int sd, const int sm0, const int sm1, bool isR, AffineBlendingModel bM) : splitDir(sd), mode0(sm0), mode1(sm1), isRegression(isR), blendModel(bM) {}
#else
  SgpmInfo() : splitDir(0), mode0(0), mode1(0) {}
  SgpmInfo(const int sd, const int sm0, const int sm1) : splitDir(sd), mode0(sm0), mode1(sm1) {}
#endif

  SgpmInfo& operator=(const SgpmInfo& other)
  {
    splitDir = other.splitDir;
    mode0 = other.mode0;
    mode1 = other.mode1;
#if RSGPM
    isRegression = other.isRegression;
    blendModel.copy(other.blendModel);
#endif
    return *this;
  }

  bool isSame(const SgpmInfo& cmp) {
    return (splitDir == cmp.splitDir
      && mode0 == cmp.mode0
      && mode1 == cmp.mode1
#if RSGPM
      && isRegression == cmp.isRegression
      && blendModel.isSame(cmp.blendModel)
#endif
      );
  }
};
#endif

#if JVET_AE0139_ALF_IMPROVED_FIXFILTER
static const int ALF_ORDER                      =                      4;
static const int NUM_FIXED_FILTERS              = 512;
static const int ALF_CLASSIFIER_FL              = 5;
static const int NUM_FIX_CLASSIFIER             = 2;
static const int NUM_SETS_FIXED_FILTERS         = 8;
static const int NUM_FIX_CANDIDATES             = 2;
static const int NUM_FIX_SETS_STORAGE           = NUM_FIX_CANDIDATES * NUM_FIX_CLASSIFIER;
static const int NUM_DIR_FIX                    = 7;
static const int NUM_ACT_FIX                    = 16;
static const int DIST_CLASS                     = 4;
static const int NUM_DIST_FIX                   = 8;
static const int NUM_CLASSES_FIX                = ((NUM_DIR_FIX*(NUM_DIR_FIX + 1))*NUM_ACT_FIX * NUM_DIST_FIX);
static const int MAX_FILTER_LENGTH_FIXED        = 13;
static const int FIX_FILTER_NUM_COEFF_9_DB_9    = 41;
static const int FIX_FILTER_NUM_COEFF_13_DB_9   = 64;
static const int ALF_PADDING_SIZE_FIXED_RESULTS =                  6;
#endif
#if JVET_AG0157_ALF_CHROMA_FIXED_FILTER
static const int ALF_CLASSIFIER_FL_CHROMA                         = 1;
static const int ALF_PADDING_SIZE_FIXED_RESULTS_CHROMA            = 6;
#endif
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF
static const int NUM_DB                         =                      3;
static const int NUM_DB_SAMPLE                  =                      5;
#endif
#if JVET_AA0095_ALF_WITH_SAMPLES_BEFORE_DBF || JVET_AE0139_ALF_IMPROVED_FIXFILTER
static const int NUM_DB_PAD                     =                      8;
#endif
#if JVET_AD0222_ALF_RESI_CLASS
static const int ALF_RESI_SHIFT_OFFSET          =                      4;
static const int NUM_RESI_ABS_PAD               =                      8;
static const int ALF_PADDING_SIZE_PRED          =                      3;
#endif
#if JVET_X0071_ALF_BAND_CLASSIFIER || JVET_AD0222_ALF_RESI_CLASS || JVET_AE0139_ALF_IMPROVED_FIXFILTER
static const int ALF_NUM_CLASSIFIER             = 1 + JVET_AD0222_ALF_RESI_CLASS + JVET_X0071_ALF_BAND_CLASSIFIER;
static const int ALF_CLASSIFIER_INDEX_BAND      = JVET_X0071_ALF_BAND_CLASSIFIER;
static const int ALF_CLASSIFIER_INDEX_RESI      = 1 + ALF_CLASSIFIER_INDEX_BAND;
static const int ALF_NUM_CLASSIFIER_STORAGE     = ALF_NUM_CLASSIFIER + JVET_AE0139_ALF_IMPROVED_FIXFILTER;
#endif
#if JVET_AD0222_ADDITIONAL_ALF_FIXEDFILTER
static const int ALF_PADDING_SIZE_GAUSS         = 2;
#endif

#if INTRA_TMP
static const int TMP_TEMPLATE_SIZE =            4; // must be multiple of 4 for SIMD
static const int TMP_MAXSIZE_DEPTH =            6; // should be log2(TMP_TEMPLATE_SIZE): keep as 6 to avoid any error
static const int USE_MORE_BLOCKSIZE_DEPTH_MAX = TMP_MAXSIZE_DEPTH - 1;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
static const int INIT_THRESHOULD_SHIFTBITS = 0;
#if JVET_AG0136_INTRA_TMP_LIC
static const int INIT_THRESHOLD_SHIFTBITS_SUPP = 0;
#endif
#else
static const int INIT_THRESHOULD_SHIFTBITS =    2;  ///< (default 2) Early skip threshold for checking distance.
#if JVET_AG0136_INTRA_TMP_LIC
static const int INIT_THRESHOLD_SHIFTBITS_SUPP = 4;
#endif
#endif
static const int TMP_SEARCH_RANGE_MULT_FACTOR = 5;
#if JVET_AD0086_ENHANCED_INTRA_TMP
static const int TMP_FUSION_NUM      = 5;
static const int TMP_GROUP_IDX       = 3;
static const int FUSION_IDX_NUM      = TMP_FUSION_NUM * TMP_GROUP_IDX;
static const int MTMP_NUM            = 19;
static const int MTMP_NUM_SPARSE     = 30;
#if JVET_AH0200_INTRA_TMP_BV_REORDER
static const int TMP_BV_REORDER_MAX = 2;
static const int TMP_REFINE_NONLIC_BV_NUM = 0;
static const int TMP_REFINE_LIC_BV_NUM = 0;
static const int TMP_SKIP_REFINE_THRESHOLD = 128;
static const int TMP_TEMPLATE_COST_SHIFT = 3;
static const double TMP_INT_BV_COST_SCALE = 0.85;
static const double TMP_ENC_REFINE_THRESHOLD = 1.1;
#endif
#if JVET_AG0136_INTRA_TMP_LIC 
static const int MTMP_NUM_SPARSE_FOR_LIC = 15;
#endif
static const int TL_NUM              = 3;
static const int TL_NUM_SPARSE       = TL_NUM << 1;
#if JVET_AG0136_INTRA_TMP_LIC 
static const int TL_NUM_SPARSE_FOR_LIC = TL_NUM;
#endif
static const int TMP_MINSR           = 64;
static const int TMP_FILTER_PADDING  = 1;
static const int TMP_BEST_CANDIDATES = TMP_FUSION_NUM;
static const int TMP_FUSION_PARAMS   = TMP_BEST_CANDIDATES + 1;
static const int TMP_FLM_PARAMS      = 6;
static const int TMP_FUSHION_CCCM_MAX_REF_SAMPLES =
  (2 * (TMP_TEMPLATE_SIZE * MAX_CU_SIZE) + TMP_TEMPLATE_SIZE * TMP_TEMPLATE_SIZE);
#if JVET_AG0136_INTRA_TMP_LIC
static const int TMP_SAMPLING_LIC_MODE_1 = 3;
static const int TMP_SAMPLING_LIC_MODE_0 = 4;
#else
static const int TMP_SAMPLING       = 3;
#endif
static const int TMP_SUBPEL_PAD_NUM = 2;
static const int TMP_MAX_SUBPEL_DIR = 8;
struct IntraTMPFusionInfo
{
  bool    bValid;
  bool    bFilter;
  int     tmpFusionIdx;
  int     tmpMaxNum;
  int     tmpFusionNumber;
  int     tmpFusionWeight[TMP_FUSION_NUM];
  int64_t tmpFushionParams[TMP_FUSION_PARAMS];
};
#else 
static const int LOG2_TMP_SAMPLING = 1;
static const int TMP_SAMPLING = 1 << LOG2_TMP_SAMPLING;
#endif 
#endif
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
static const int TMP_NUM_MERGE_CANDS = 10;
#endif
#if JVET_AH0055_INTRA_TMP_ARBVP
static const int NUM_TMP_ARBVP = 20;
static const int EBVP_RANGE = 1;
#endif
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
static const int NUM_TMP_ARBVP_S = 5;
static const int TMP_MRG_REG_ID = 6;
static const int INIT_TL_POS = (MTMP_NUM - TL_NUM_SPARSE);
#endif
#if JVET_AG0152_SGPM_ITMP_IBC
static const int SGPM_NUM_BVS = 6; // maximum BVs to be considered into the list for Itmp-Sgpm
static const int SGPM_BV_START_IDX = NUM_LUMA_MODE;
#endif
#if JVET_AL0153_ALF_CCCM
struct lfCccmCand
{
  int8_t windowSize;
  int8_t modelType;
};
static constexpr int lfCccmMaxNumCands = 2;
#if JVET_AM0063_ALF_CCCM_ADAPTIVE_FACTOR
static constexpr int MAX_NUM_FACTOR_LF_CCCM = 4;
#endif
#endif
//! \}
// NNIF interface
#if JVET_AF0085_RESIDUAL_ADJ
static const int MAX_PRM_NUM              = 2;
#endif

#endif // end of #ifndef  __COMMONDEF__

