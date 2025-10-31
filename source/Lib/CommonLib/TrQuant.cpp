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

/** \file     TrQuant.cpp
    \brief    transform and quantization class
*/

#include "TrQuant.h"
#include "TrQuant_EMT.h"

#include "UnitTools.h"
#include "ContextModelling.h"
#include "CodingStructure.h"

#include "dtrace_buffer.h"

#include <stdlib.h>
#include <limits>
#include <memory.h>

#include "QuantRDOQ.h"
#include "DepQuant.h"

#if RExt__DECODER_DEBUG_TOOL_STATISTICS
#include "CommonLib/CodingStatistics.h"
#endif

struct coeffGroupRDStats
{
  int    iNNZbeforePos0;
  double d64CodedLevelandDist; // distortion and level cost only
  double d64UncodedDist;    // all zero coded block distortion
  double d64SigCost;
  double d64SigCost_0;
};

//! \ingroup CommonLib
//! \{

static inline int64_t square( const int d ) { return d * (int64_t)d; }

template<int signedMode> std::pair<int64_t,int64_t> fwdTransformCbCr( const PelBuf &resCb, const PelBuf &resCr, PelBuf& resC1, PelBuf& resC2 )
{
  const Pel*  cb  = resCb.buf;
  const Pel*  cr  = resCr.buf;
  Pel*        c1  = resC1.buf;
  Pel*        c2  = resC2.buf;
  int64_t     d1  = 0;
  int64_t     d2  = 0;
  for( SizeType y = 0; y < resCb.height; y++, cb += resCb.stride, cr += resCr.stride, c1 += resC1.stride, c2 += resC2.stride )
  {
    for( SizeType x = 0; x < resCb.width; x++ )
    {
      int cbx = cb[x], crx = cr[x];
      if      ( signedMode ==  1 )
      {
        c1[x] = Pel( ( 4*cbx + 2*crx ) / 5 );
        d1   += square( cbx - c1[x] ) + square( crx - (c1[x]>>1) );
      }
      else if ( signedMode == -1 )
      {
        c1[x] = Pel( ( 4*cbx - 2*crx ) / 5 );
        d1   += square( cbx - c1[x] ) + square( crx - (-c1[x]>>1) );
      }
      else if ( signedMode ==  2 )
      {
        c1[x] = Pel( ( cbx + crx ) / 2 );
        d1   += square( cbx - c1[x] ) + square( crx - c1[x] );
      }
      else if ( signedMode == -2 )
      {
        c1[x] = Pel( ( cbx - crx ) / 2 );
        d1   += square( cbx - c1[x] ) + square( crx + c1[x] );
      }
      else if ( signedMode ==  3 )
      {
        c2[x] = Pel( ( 4*crx + 2*cbx ) / 5 );
        d1   += square( cbx - (c2[x]>>1) ) + square( crx - c2[x] );
      }
      else if ( signedMode == -3 )
      {
        c2[x] = Pel( ( 4*crx - 2*cbx ) / 5 );
        d1   += square( cbx - (-c2[x]>>1) ) + square( crx - c2[x] );
      }
      else
      {
        d1   += square( cbx );
        d2   += square( crx );
      }
    }
  }
  return std::make_pair(d1,d2);
}

template<int signedMode> void invTransformCbCr( PelBuf &resCb, PelBuf &resCr )
{
  Pel*  cb  = resCb.buf;
  Pel*  cr  = resCr.buf;
  for( SizeType y = 0; y < resCb.height; y++, cb += resCb.stride, cr += resCr.stride )
  {
    for( SizeType x = 0; x < resCb.width; x++ )
    {
      if (signedMode == 1)
      {
        cr[x] = cb[x] >> 1;
      }
      else if (signedMode == -1)
      {
        cr[x] = -cb[x] >> 1;
      }
      else if (signedMode == 2)
      {
        cr[x] = cb[x];
      }
      else if (signedMode == -2)
      {
        // non-normative clipping to prevent 16-bit overflow
        cr[x] = (cb[x] == -32768 && sizeof(Pel) == 2) ? 32767 : -cb[x];
      }
      else if (signedMode == 3)
      {
        cb[x] = cr[x] >> 1;
      }
      else if (signedMode == -3)
      {
        cb[x] = -cr[x] >> 1;
      }
    }
  }
}

// ====================================================================================================================
// TrQuant class member functions
// ====================================================================================================================
TrQuant::TrQuant() : m_quant( nullptr )
{
  // allocate temporary buffers
  {
    m_invICT      = m_invICTMem + maxAbsIctMode;
    m_invICT[ 0]  = invTransformCbCr< 0>;
    m_invICT[ 1]  = invTransformCbCr< 1>;
    m_invICT[-1]  = invTransformCbCr<-1>;
    m_invICT[ 2]  = invTransformCbCr< 2>;
    m_invICT[-2]  = invTransformCbCr<-2>;
    m_invICT[ 3]  = invTransformCbCr< 3>;
    m_invICT[-3]  = invTransformCbCr<-3>;
    m_fwdICT      = m_fwdICTMem + maxAbsIctMode;
    m_fwdICT[ 0]  = fwdTransformCbCr< 0>;
    m_fwdICT[ 1]  = fwdTransformCbCr< 1>;
    m_fwdICT[-1]  = fwdTransformCbCr<-1>;
    m_fwdICT[ 2]  = fwdTransformCbCr< 2>;
    m_fwdICT[-2]  = fwdTransformCbCr<-2>;
    m_fwdICT[ 3]  = fwdTransformCbCr< 3>;
    m_fwdICT[-3]  = fwdTransformCbCr<-3>;
  }
}

TrQuant::~TrQuant()
{
  if( m_quant )
  {
    delete m_quant;
    m_quant = nullptr;
  }
}

void TrQuant::xDeQuant(const TransformUnit &tu,
                             CoeffBuf      &dstCoeff,
                       const ComponentID   &compID,
                       const QpParam       &cQP)
{
  m_quant->dequant( tu, dstCoeff, compID, cQP );
}

void TrQuant::init( const Quant* otherQuant,
                    const uint32_t uiMaxTrSize,
                    const bool bUseRDOQ,
                    const bool bUseRDOQTS,
                    const bool useSelectiveRDOQ,
                    const bool bEnc
)
{
  delete m_quant;
  m_quant = nullptr;

  m_quant = new DepQuant(otherQuant, bEnc);

  if( m_quant )
  {
    m_quant->init( uiMaxTrSize, bUseRDOQ, bUseRDOQTS, useSelectiveRDOQ );
  }

  m_fwdTx[TransType::DCT2][0] = fastForwardDCT2_B2;
  m_fwdTx[TransType::DCT2][1] = fastForwardDCT2_B4;
  m_fwdTx[TransType::DCT2][2] = fastForwardDCT2_B8;
  m_fwdTx[TransType::DCT2][3] = fastForwardDCT2_B16;
  m_fwdTx[TransType::DCT2][4] = fastForwardDCT2_B32;
  m_fwdTx[TransType::DCT2][5] = fastForwardDCT2_B64;
#if TU_256
  m_fwdTx[TransType::DCT2][6] = fastForwardDCT2_B128;
  m_fwdTx[TransType::DCT2][7] = fastForwardDCT2_B256;
#endif

  m_fwdTx[TransType::DCT8][0] = nullptr;
  m_fwdTx[TransType::DCT8][1] = fastForwardDCT8_B4;
  m_fwdTx[TransType::DCT8][2] = fastForwardDCT8_B8;
  m_fwdTx[TransType::DCT8][3] = fastForwardDCT8_B16;
  m_fwdTx[TransType::DCT8][4] = fastForwardDCT8_B32;
#if !TU_256
  m_fwdTx[TransType::DCT8][5] = nullptr;
#else
  m_fwdTx[TransType::DCT8][5] = fastForwardDCT8_B64;
  m_fwdTx[TransType::DCT8][6] = fastForwardDCT8_B128;
  m_fwdTx[TransType::DCT8][7] = fastForwardDCT8_B256;
#endif

  m_fwdTx[TransType::DST7][0] = nullptr;
  m_fwdTx[TransType::DST7][1] = fastForwardDST7_B4;
  m_fwdTx[TransType::DST7][2] = fastForwardDST7_B8;
  m_fwdTx[TransType::DST7][3] = fastForwardDST7_B16;
  m_fwdTx[TransType::DST7][4] = fastForwardDST7_B32;
#if !TU_256
  m_fwdTx[TransType::DST7][5] = nullptr;
#else
  m_fwdTx[TransType::DST7][5] = fastForwardDST7_B64;
  m_fwdTx[TransType::DST7][6] = fastForwardDST7_B128;
  m_fwdTx[TransType::DST7][7] = fastForwardDST7_B256;
#endif

  m_invTx[TransType::DCT2][0] = fastInverseDCT2_B2;
  m_invTx[TransType::DCT2][1] = fastInverseDCT2_B4;
  m_invTx[TransType::DCT2][2] = fastInverseDCT2_B8;
  m_invTx[TransType::DCT2][3] = fastInverseDCT2_B16;
  m_invTx[TransType::DCT2][4] = fastInverseDCT2_B32;
  m_invTx[TransType::DCT2][5] = fastInverseDCT2_B64;
#if TU_256
  m_invTx[TransType::DCT2][6] = fastInverseDCT2_B128;
  m_invTx[TransType::DCT2][7] = fastInverseDCT2_B256;
#endif

  m_invTx[TransType::DCT8][0] = nullptr;
  m_invTx[TransType::DCT8][1] = fastInverseDCT8_B4;
  m_invTx[TransType::DCT8][2] = fastInverseDCT8_B8;
  m_invTx[TransType::DCT8][3] = fastInverseDCT8_B16;
  m_invTx[TransType::DCT8][4] = fastInverseDCT8_B32;
#if !TU_256
  m_invTx[TransType::DCT8][5] = nullptr;
#else
  m_invTx[TransType::DCT8][5] = fastInverseDCT8_B64;
  m_invTx[TransType::DCT8][6] = fastInverseDCT8_B128;
  m_invTx[TransType::DCT8][7] = fastInverseDCT8_B256;
#endif

  m_invTx[TransType::DST7][0] = nullptr;
  m_invTx[TransType::DST7][1] = fastInverseDST7_B4;
  m_invTx[TransType::DST7][2] = fastInverseDST7_B8;
  m_invTx[TransType::DST7][3] = fastInverseDST7_B16;
  m_invTx[TransType::DST7][4] = fastInverseDST7_B32;
#if !TU_256
  m_invTx[TransType::DST7][5] = nullptr;
#else
  m_invTx[TransType::DST7][5] = fastInverseDST7_B64;
  m_invTx[TransType::DST7][6] = fastInverseDST7_B128;
  m_invTx[TransType::DST7][7] = fastInverseDST7_B256;
#endif
#if JVET_W0103_INTRA_MTS
  m_fwdTx[TransType::DCT5][0] = nullptr;
  m_fwdTx[TransType::DCT5][1] = fastForwardDCT5_B4;
  m_fwdTx[TransType::DCT5][2] = fastForwardDCT5_B8;
  m_fwdTx[TransType::DCT5][3] = fastForwardDCT5_B16;
  m_fwdTx[TransType::DCT5][4] = fastForwardDCT5_B32;
  m_fwdTx[TransType::DCT5][5] = fastForwardDCT5_B64;
  m_fwdTx[TransType::DCT5][6] = fastForwardDCT5_B128;
  m_fwdTx[TransType::DCT5][7] = fastForwardDCT5_B256;

  m_invTx[TransType::DCT5][0] = nullptr;      
  m_invTx[TransType::DCT5][1] = fastInverseDCT5_B4;
  m_invTx[TransType::DCT5][2] = fastInverseDCT5_B8;
  m_invTx[TransType::DCT5][3] = fastInverseDCT5_B16;
  m_invTx[TransType::DCT5][4] = fastInverseDCT5_B32;
  m_invTx[TransType::DCT5][5] = fastInverseDCT5_B64;
  m_invTx[TransType::DCT5][6] = fastInverseDCT5_B128;
  m_invTx[TransType::DCT5][7] = fastInverseDCT5_B256;

  m_fwdTx[TransType::DST4][0] = nullptr;
  m_fwdTx[TransType::DST4][1] = fastForwardDST4_B4;
  m_fwdTx[TransType::DST4][2] = fastForwardDST4_B8;
  m_fwdTx[TransType::DST4][3] = fastForwardDST4_B16;
  m_fwdTx[TransType::DST4][4] = fastForwardDST4_B32;
  m_fwdTx[TransType::DST4][5] = fastForwardDST4_B64;
  m_fwdTx[TransType::DST4][6] = fastForwardDST4_B128;
  m_fwdTx[TransType::DST4][7] = fastForwardDST4_B256;

  m_invTx[TransType::DST4][0] = nullptr;   
  m_invTx[TransType::DST4][1] = fastInverseDST4_B4;
  m_invTx[TransType::DST4][2] = fastInverseDST4_B8;
  m_invTx[TransType::DST4][3] = fastInverseDST4_B16;
  m_invTx[TransType::DST4][4] = fastInverseDST4_B32;
  m_invTx[TransType::DST4][5] = fastInverseDST4_B64;
  m_invTx[TransType::DST4][6] = fastInverseDST4_B128;
  m_invTx[TransType::DST4][7] = fastInverseDST4_B256;

  m_fwdTx[TransType::DST1][0] = nullptr;
  m_fwdTx[TransType::DST1][1] = fastForwardDST1_B4;
  m_fwdTx[TransType::DST1][2] = fastForwardDST1_B8;
  m_fwdTx[TransType::DST1][3] = fastForwardDST1_B16;
  m_fwdTx[TransType::DST1][4] = fastForwardDST1_B32;
  m_fwdTx[TransType::DST1][5] = fastForwardDST1_B64;
  m_fwdTx[TransType::DST1][6] = fastForwardDST1_B128;
  m_fwdTx[TransType::DST1][7] = fastForwardDST1_B256;

  m_invTx[TransType::DST1][0] = nullptr;      
  m_invTx[TransType::DST1][1] = fastInverseDST1_B4;
  m_invTx[TransType::DST1][2] = fastInverseDST1_B8;
  m_invTx[TransType::DST1][3] = fastInverseDST1_B16;
  m_invTx[TransType::DST1][4] = fastInverseDST1_B32;
  m_invTx[TransType::DST1][5] = fastInverseDST1_B64;
  m_invTx[TransType::DST1][6] = fastInverseDST1_B128;
  m_invTx[TransType::DST1][7] = fastInverseDST1_B256;

  m_fwdTx[TransType::IDTR][0] = nullptr;
  m_fwdTx[TransType::IDTR][1] = fastForwardIDTR_B4;
  m_fwdTx[TransType::IDTR][2] = fastForwardIDTR_B8;
  m_fwdTx[TransType::IDTR][3] = fastForwardIDTR_B16;
  m_fwdTx[TransType::IDTR][4] = fastForwardIDTR_B32;
  m_fwdTx[TransType::IDTR][5] = fastForwardIDTR_B64;
  m_fwdTx[TransType::IDTR][6] = fastForwardIDTR_B128;
  m_fwdTx[TransType::IDTR][7] = fastForwardIDTR_B256;

  m_invTx[TransType::IDTR][0] = nullptr;   
  m_invTx[TransType::IDTR][1] = fastInverseIDTR_B4;
  m_invTx[TransType::IDTR][2] = fastInverseIDTR_B8;
  m_invTx[TransType::IDTR][3] = fastInverseIDTR_B16;
  m_invTx[TransType::IDTR][4] = fastInverseIDTR_B32;
  m_invTx[TransType::IDTR][5] = fastInverseIDTR_B64;
  m_invTx[TransType::IDTR][6] = fastInverseIDTR_B128;
  m_invTx[TransType::IDTR][7] = fastInverseIDTR_B256;
#endif
#if JVET_AA0133_INTER_MTS_OPT
  m_fwdTx[TransType::KLT0][0] = nullptr;
  m_fwdTx[TransType::KLT0][1] = fastForwardKLT0_B4;
  m_fwdTx[TransType::KLT0][2] = fastForwardKLT0_B8;
  m_fwdTx[TransType::KLT0][3] = fastForwardKLT0_B16;

  m_invTx[TransType::KLT0][0] = nullptr;
  m_invTx[TransType::KLT0][1] = fastInverseKLT0_B4;
  m_invTx[TransType::KLT0][2] = fastInverseKLT0_B8;
  m_invTx[TransType::KLT0][3] = fastInverseKLT0_B16;

  m_fwdTx[TransType::KLT1][0] = nullptr;
  m_fwdTx[TransType::KLT1][1] = fastForwardKLT1_B4;
  m_fwdTx[TransType::KLT1][2] = fastForwardKLT1_B8;
  m_fwdTx[TransType::KLT1][3] = fastForwardKLT1_B16;

  m_invTx[TransType::KLT1][0] = nullptr;
  m_invTx[TransType::KLT1][1] = fastInverseKLT1_B4;
  m_invTx[TransType::KLT1][2] = fastInverseKLT1_B8;
  m_invTx[TransType::KLT1][3] = fastInverseKLT1_B16;
#endif
#if INTRA_TRANS_ENC_OPT
  m_fwdLfnst = forwardLfnst;
  m_invLfnst = inverseLfnst;
#endif
#if JVET_AC0130_NSPT && INTRA_TRANS_ENC_OPT
  m_computeFwdNspt = computeFwdNspt;
  m_computeInvNspt = computeInvNspt;
#endif
#ifdef TARGET_SIMD_X86
  initX86();
#endif
}

void TrQuant::fwdLfnstNxN( TCoeff* src, TCoeff* dst, const uint32_t mode, const uint32_t index, const uint32_t size, int zeroOutSize
#if JVET_W0119_LFNST_EXTENSION
                          , bool lfnstExtFlag
#endif
)
{
#if JVET_W0119_LFNST_EXTENSION
  CHECK(index >= 4, "Wrong index");
  const int8_t* trMat  = lfnstExtFlag
                           ? ((size > 8) ? g_extLfnst16x16[mode][index][0]
                                         : ((size > 4) ? g_extLfnst8x8[mode][index][0] : g_extLfnst4x4[mode][index][0]))
                                      : ( ( size > 4 ) ? g_vvcLfnst8x8[ mode ][ index ][ 0 ] : g_vvcLfnst4x4[ mode ][ index ][ 0 ] );
  const int     trSize = lfnstExtFlag ? ( ( size > 8 ) ? L16W : ( ( size > 4 ) ? L8W : 16 ) )
                                      : ( ( size > 4 ) ? 48 : 16 );
#else
  CHECK(index >= 3, "Wrong index");
  const int8_t* trMat  = (size > 4) ? g_vvcLfnst8x8[mode][index][0] : g_vvcLfnst4x4[mode][index][0];
  const int     trSize = ( size > 4 ) ? 48 : 16;
#endif
#if !INTRA_TRANS_ENC_OPT
  TCoeff        coef;
#endif
  TCoeff*       out    = dst;
#if INTRA_TRANS_ENC_OPT
  m_fwdLfnst(src, out, trMat, trSize, zeroOutSize);
#else
  for( int j = 0; j < zeroOutSize; j++ )
  {
    TCoeff*          srcPtr   = src;
    const int8_t* trMatTmp = trMat;
    coef = 0;
    for( int i = 0; i < trSize; i++ )
    {
      coef += *srcPtr++ * *trMatTmp++;
    }
    *out++ = ( coef + 64 ) >> 7;
    trMat += trSize;
  }
#endif
  std::fill_n( out, trSize - zeroOutSize, 0 );
}

void TrQuant::invLfnstNxN( TCoeff* src, TCoeff* dst, const uint32_t mode, const uint32_t index, const uint32_t size, int zeroOutSize, const int maxLog2TrDynamicRange
#if JVET_W0119_LFNST_EXTENSION
                          , bool lfnstExtFlag
#endif
)
{
  const TCoeff    outputMinimum         = -( 1 << maxLog2TrDynamicRange );
  const TCoeff    outputMaximum         =  ( 1 << maxLog2TrDynamicRange ) - 1;

#if JVET_W0119_LFNST_EXTENSION
  CHECK( index >= 4, "Wrong index" );
  const int8_t*   trMat  = lfnstExtFlag ? ( ( size > 8 ) ? g_extLfnst16x16[ mode ][ index ][ 0 ] : ( ( size > 4 ) ? g_extLfnst8x8[ mode ][ index ][ 0 ] : g_extLfnst4x4[ mode ][ index ][ 0 ] ) )
                                        : ( ( size > 4 ) ? g_vvcLfnst8x8[ mode ][ index ][ 0 ] : g_vvcLfnst4x4[ mode ][ index ][ 0 ] );
  const int       trSize = lfnstExtFlag ? ( ( size > 8 ) ? L16W : ( ( size > 4 ) ? L8W : 16 ) )
                                        : ( ( size > 4 ) ? 48 : 16 );
#else
  CHECK( index >= 3, "Wrong index" );
  const int8_t*   trMat                 =  ( size > 4 ) ? g_vvcLfnst8x8[ mode ][ index ][ 0 ] : g_vvcLfnst4x4[ mode ][ index ][ 0 ];
  const int       trSize                =  ( size > 4 ) ? 48 : 16;
#endif
#if !INTRA_TRANS_ENC_OPT 
  TCoeff          resi;
#endif
  TCoeff*         out                   =  dst;
#if INTRA_TRANS_ENC_OPT 
  m_invLfnst(src, out, trMat, trSize, zeroOutSize, outputMinimum, outputMaximum);
#else
  for( int j = 0; j < trSize; j++ )
  {
    resi = 0;
    const int8_t* trMatTmp = trMat;
    TCoeff*       srcPtr   = src;
    for( int i = 0; i < zeroOutSize; i++ )
    {
      resi += *srcPtr++ * *trMatTmp;
      trMatTmp += trSize;
    }
    *out++ = Clip3<TCoeff>( outputMinimum, outputMaximum, ( resi + 64 ) >> 7 );
    trMat++;
  }
#endif
}

void TrQuant::xInvLfnst( const TransformUnit &tu, const ComponentID compID )
{
  const int maxLog2TrDynamicRange = tu.cs->sps->getMaxLog2TrDynamicRange(toChannelType(compID));
  const CompArea& area     = tu.blocks[ compID ];
  const uint32_t  width    = area.width;
  const uint32_t  height   = area.height;
  const uint32_t  lfnstIdx = tu.cu->lfnstIdx;
  if (TU::isLfnstAppliedToComponent(tu, compID))
  {
#if JVET_AC0130_NSPT
    bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
    if( allowNspt )
    {
      return;
    }
#endif
    const int widthIdx       = gp_sizeIdxInfo->idxFrom(  width );
    const int heightIdx      = gp_sizeIdxInfo->idxFrom( height );
#if JVET_W0119_LFNST_EXTENSION
    const bool whge4         = tu.cu->cs->sps->getUseLfnstExt() ? getUseLfnst16( width, height ) : false;
    const bool whge3         = getUseLfnst8 ( width, height );
    const ScanElement * scan = whge4 ? g_coefTopLeftDiagScan16x16[ widthIdx ] : ( whge3 ? g_coefTopLeftDiagScan8x8[ widthIdx ] : g_scanOrder[ SCAN_GROUPED_4x4 ][ CoeffScanType::DIAG ][ widthIdx ][ heightIdx ] );
#else
    const bool whge3 = width >= 8 && height >= 8;
    const ScanElement * scan = whge3 ? g_coefTopLeftDiagScan8x8[ widthIdx ] : g_scanOrder[ SCAN_GROUPED_4x4 ][ CoeffScanType::DIAG ][ widthIdx ][ heightIdx ];
#endif

    
    uint32_t intraMode = TU::getFinalIntraModeForTransform( tu, compID
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    )
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    .first
#endif
    ;

#if JVET_W0119_LFNST_EXTENSION
    if( lfnstIdx < ( tu.cu->cs->sps->getUseLfnstExt() ? 4 : 3 ) )
#else
    if( lfnstIdx < 3 )
#endif
    {
#if RExt__DECODER_DEBUG_TOOL_STATISTICS
      CodingStatistics::IncrementStatisticTool( CodingStatisticsClassType { STATS__TOOL_LFNST, width, height, compID } );
#endif
      bool          transposeFlag   = getTransposeFlag( intraMode );
#if JVET_W0119_LFNST_EXTENSION
      const int     sbSize          = whge4 ? 16 : ( whge3 ? 8 : 4 );
#else
      const int     sbSize          = whge3 ? 8 : 4;
      bool          tu4x4Flag       = ( width == 4 && height == 4 );
      bool          tu8x8Flag       = ( width == 8 && height == 8 );
#endif
      TCoeff*       lfnstTemp;
      TCoeff*       coeffTemp;
      int           y;
      lfnstTemp   = m_tempInMatrix;   // inverse spectral rearrangement
      coeffTemp   = m_tempCoeff;
      TCoeff *dst = lfnstTemp;

      const ScanElement *scanPtr = scan;
#if JVET_W0119_LFNST_EXTENSION
      int numLfnstCoeff = tu.cu->cs->sps->getUseLfnstExt() ? ( whge4 ? L16H : ( whge3 ? L8H : 16 ) ) : 16;
      for( y = 0; y < numLfnstCoeff; y++ )
#else
      for (y = 0; y < 16; y++)
#endif
      {
        *dst++ = coeffTemp[ scanPtr->idx ];
        scanPtr++;
      }

#if JVET_W0119_LFNST_EXTENSION
      int zeroOutSize = getLfnstMatrixDim( width, height, tu.cu->cs->sps->getUseLfnstExt() );
      uint32_t mode = tu.cu->cs->sps->getUseLfnstExt() ? g_extLfnstLut[ intraMode ] : g_vvcLfnstLut[ intraMode ];
      invLfnstNxN( m_tempInMatrix, m_tempOutMatrix, mode, lfnstIdx - 1, sbSize, zeroOutSize, maxLog2TrDynamicRange, tu.cu->cs->sps->getUseLfnstExt() );
#else
      invLfnstNxN( m_tempInMatrix, m_tempOutMatrix, g_vvcLfnstLut[ intraMode ], lfnstIdx - 1, sbSize, ( tu4x4Flag || tu8x8Flag ) ? 8 : 16, maxLog2TrDynamicRange );
#endif
      lfnstTemp = m_tempOutMatrix;   // inverse spectral rearrangement

      if (transposeFlag)
      {
        if (sbSize == 4)
        {
          for (y = 0; y < 4; y++)
          {
            coeffTemp[0] = lfnstTemp[0];
            coeffTemp[1] = lfnstTemp[4];
            coeffTemp[2] = lfnstTemp[8];
            coeffTemp[3] = lfnstTemp[12];
            lfnstTemp++;
            coeffTemp += width;
          }
        }
#if JVET_W0119_LFNST_EXTENSION
        else if (sbSize == 8)
#else
        else   // ( sbSize == 8 )
#endif
        {
          for (y = 0; y < 8; y++)
          {
            coeffTemp[0] = lfnstTemp[0];
            coeffTemp[1] = lfnstTemp[8];
            coeffTemp[2] = lfnstTemp[16];
            coeffTemp[3] = lfnstTemp[24];
#if !JVET_W0119_LFNST_EXTENSION
            if (y < 4)
#endif
            {
              coeffTemp[4] = lfnstTemp[32];
              coeffTemp[5] = lfnstTemp[36];
              coeffTemp[6] = lfnstTemp[40];
              coeffTemp[7] = lfnstTemp[44];
            }
            lfnstTemp++;
            coeffTemp += width;
          }
        }
#if JVET_W0119_LFNST_EXTENSION
        else // (sbSize == 16)
        {
          for( y = 0; y < 12; y++ )
          {
            coeffTemp[ 0 ] = lfnstTemp[  0 ];  coeffTemp[ 1 ] = lfnstTemp[ 12 ];
            coeffTemp[ 2 ] = lfnstTemp[ 24 ];  coeffTemp[ 3 ] = lfnstTemp[ 36 ];

            if( y < 8 )
            {
              coeffTemp[ 4 ] = lfnstTemp[ 48 ];  coeffTemp[ 5 ] = lfnstTemp[ 56 ];
              coeffTemp[ 6 ] = lfnstTemp[ 64 ];  coeffTemp[ 7 ] = lfnstTemp[ 72 ];
            }

            if( y < 4 )
            {
              coeffTemp[  8 ] = lfnstTemp[ 80 ];  coeffTemp[  9 ] = lfnstTemp[ 84 ];
              coeffTemp[ 10 ] = lfnstTemp[ 88 ];  coeffTemp[ 11 ] = lfnstTemp[ 92 ];
            }
            lfnstTemp++;
            coeffTemp += width;
          }
        }
#endif
      }
      else
      {
#if JVET_W0119_LFNST_EXTENSION
        if( sbSize == 16 )
        {
          for( y = 0; y < 12; y++ )
          {
            uint32_t uiStride = ( y < 4 ) ? 12 : ( ( y < 8 ) ? 8 : 4 );
            ::memcpy( coeffTemp, lfnstTemp, uiStride * sizeof( TCoeff ) );
            lfnstTemp += uiStride;
            coeffTemp += width;
          }
        }
        else
        {
#endif
        for (y = 0; y < sbSize; y++)
        {
#if JVET_W0119_LFNST_EXTENSION
          uint32_t uiStride = tu.cu->cs->sps->getUseLfnstExt() ? sbSize : ( ( y < 4 ) ? sbSize : 4 );
#else
          uint32_t uiStride = (y < 4) ? sbSize : 4;
#endif
          ::memcpy(coeffTemp, lfnstTemp, uiStride * sizeof(TCoeff));
          lfnstTemp += uiStride;
          coeffTemp += width;
        }
#if JVET_W0119_LFNST_EXTENSION
        }
#endif
      }
    }
  }
}

void TrQuant::xFwdLfnst( const TransformUnit &tu, const ComponentID compID, const bool loadTr )
{
  const CompArea& area     = tu.blocks[ compID ];
  const uint32_t  width    = area.width;
  const uint32_t  height   = area.height;
  const uint32_t  lfnstIdx = tu.cu->lfnstIdx;
#if JVET_AI0050_INTER_MTSS
  const uint32_t  lfnstIntra = tu.cu->lfnstIntra;
#endif
  if (TU::isLfnstAppliedToComponent(tu, compID))
  {
#if JVET_AC0130_NSPT
    bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
    if( allowNspt )
    {
      return;
    }
#endif
    const int widthIdx       = gp_sizeIdxInfo->idxFrom( width );
    const int heightIdx      = gp_sizeIdxInfo->idxFrom( height );
#if JVET_W0119_LFNST_EXTENSION
    const bool whge4         = tu.cu->cs->sps->getUseLfnstExt() ? getUseLfnst16( width, height ) : false;  // width >= 16 && height >= 16;
    const bool whge3         = getUseLfnst8( width, height );
    const ScanElement * scan = whge4 ? g_coefTopLeftDiagScan16x16[ widthIdx ] : ( whge3 ? g_coefTopLeftDiagScan8x8[ widthIdx ] : g_scanOrder[ SCAN_GROUPED_4x4 ][ CoeffScanType::DIAG ][ widthIdx ][ heightIdx ] );
#else
    const bool whge3 = width >= 8 && height >= 8;
    const ScanElement * scan = whge3 ? g_coefTopLeftDiagScan8x8[ widthIdx ] : g_scanOrder[ SCAN_GROUPED_4x4 ][ CoeffScanType::DIAG ][ widthIdx ][ heightIdx ];
#endif

    uint32_t intraMode = TU::getFinalIntraModeForTransform( tu, compID
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    )
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
      .first
#endif
      ;


#if JVET_W0119_LFNST_EXTENSION
    if( lfnstIdx < ( tu.cu->cs->sps->getUseLfnstExt() ? 4 : 3 ) )
#else
    if( lfnstIdx < 3 )
#endif
    {
      bool            transposeFlag   = getTransposeFlag( intraMode );
#if JVET_W0119_LFNST_EXTENSION
      const int       sbSize          = whge4 ? 16 : ( whge3 ? 8 : 4 );
#else
      const int       sbSize          = whge3 ? 8 : 4;
      bool            tu4x4Flag       = ( width == 4 && height == 4 );
      bool            tu8x8Flag       = ( width == 8 && height == 8 );
#endif
      TCoeff*         lfnstTemp;
      TCoeff*         coeffTemp;
#if JVET_AG0061_INTER_LFNST_NSPT
#if JVET_AI0050_INTER_MTSS
      MtsType mtsType = lfnstIdx
                          ? (lfnstIntra ? MtsType::LFNST_SET1_IDX0 : MtsType::LFNST_SET0_IDX0) + (lfnstIdx - 1)
                          : tu.mtsIdx[compID];
#else
      MtsType mtsType = lfnstIdx ? MtsType::LFNST_SET0_IDX0 + (lfnstIdx - 1) : tu.mtsIdx[compID];
#endif
#else
      MtsType mtsType = tu.mtsIdx[compID];
#endif
      TCoeff* tempCoeff = loadTr ? m_mtsCoeffs[mtsType] : m_tempCoeff;

      int y;
      lfnstTemp = m_tempInMatrix;   // forward low frequency non-separable transform
      coeffTemp = tempCoeff;

      if (transposeFlag)
      {
        if (sbSize == 4)
        {
          for (y = 0; y < 4; y++)
          {
            lfnstTemp[0]  = coeffTemp[0];
            lfnstTemp[4]  = coeffTemp[1];
            lfnstTemp[8]  = coeffTemp[2];
            lfnstTemp[12] = coeffTemp[3];
            lfnstTemp++;
            coeffTemp += width;
          }
        }
#if JVET_W0119_LFNST_EXTENSION
        else if( sbSize == 8 )
#else
        else   // ( sbSize == 8 )
#endif
        {
          for (y = 0; y < 8; y++)
          {
            lfnstTemp[0]  = coeffTemp[0];
            lfnstTemp[8]  = coeffTemp[1];
            lfnstTemp[16] = coeffTemp[2];
            lfnstTemp[24] = coeffTemp[3];
#if !JVET_W0119_LFNST_EXTENSION
            if (y < 4)
#endif
            {
              lfnstTemp[32] = coeffTemp[4];
              lfnstTemp[36] = coeffTemp[5];
              lfnstTemp[40] = coeffTemp[6];
              lfnstTemp[44] = coeffTemp[7];
            }
            lfnstTemp++;
            coeffTemp += width;
          }
        }
#if JVET_W0119_LFNST_EXTENSION
        else   // (sbSize == 16)
        {
          for (y = 0; y < 12; y++)
          {
            lfnstTemp[0]  = coeffTemp[0];
            lfnstTemp[12] = coeffTemp[1];
            lfnstTemp[24] = coeffTemp[2];
            lfnstTemp[36] = coeffTemp[3];

            if (y < 8)
            {
              lfnstTemp[48] = coeffTemp[4];
              lfnstTemp[56] = coeffTemp[5];
              lfnstTemp[64] = coeffTemp[6];
              lfnstTemp[72] = coeffTemp[7];
            }

            if (y < 4)
            {
              lfnstTemp[80] = coeffTemp[8];
              lfnstTemp[84] = coeffTemp[9];
              lfnstTemp[88] = coeffTemp[10];
              lfnstTemp[92] = coeffTemp[11];
            }
            lfnstTemp++;
            coeffTemp += width;
          }
        }
#endif
      }
      else
      {
#if JVET_W0119_LFNST_EXTENSION
        if( sbSize == 16 )
        {
          for( y = 0; y < 16; y++ )
          {
            uint32_t uiStride = ( y < 4 ) ? 12 : ( ( y < 8 ) ? 8 : 4 );
            ::memcpy( lfnstTemp, coeffTemp, uiStride * sizeof( TCoeff ) );
            lfnstTemp += uiStride;
            coeffTemp += width;
          }
        }
        else
        {
#endif
        for (y = 0; y < sbSize; y++)
        {
#if JVET_W0119_LFNST_EXTENSION
          uint32_t uiStride = tu.cu->cs->sps->getUseLfnstExt() ? sbSize : ( ( y < 4 ) ? sbSize : 4 );
#else
          uint32_t uiStride = ( y < 4 ) ? sbSize : 4;
#endif
          ::memcpy( lfnstTemp, coeffTemp, uiStride * sizeof( TCoeff ) );
          lfnstTemp += uiStride;
          coeffTemp += width;
        }
#if JVET_W0119_LFNST_EXTENSION
        }
#endif
      }

#if JVET_W0119_LFNST_EXTENSION
      int zeroOutSize = getLfnstMatrixDim( width, height, tu.cu->cs->sps->getUseLfnstExt() );
      uint32_t mode = tu.cu->cs->sps->getUseLfnstExt() ? g_extLfnstLut[ intraMode ] : g_vvcLfnstLut[ intraMode ];
      fwdLfnstNxN( m_tempInMatrix, m_tempOutMatrix, mode, lfnstIdx - 1, sbSize, zeroOutSize, tu.cu->cs->sps->getUseLfnstExt() );
#else
      fwdLfnstNxN( m_tempInMatrix, m_tempOutMatrix, g_vvcLfnstLut[ intraMode ], lfnstIdx - 1, sbSize, ( tu4x4Flag || tu8x8Flag ) ? 8 : 16 );
#endif

      lfnstTemp         = m_tempOutMatrix;   // forward spectral rearrangement
      coeffTemp         = tempCoeff;
#if JVET_W0119_LFNST_EXTENSION
      int lfnstCoeffNum = tu.cu->cs->sps->getUseLfnstExt() ? ( ( sbSize > 8 ) ? L16W : ( ( sbSize > 4 ) ? L8W : 16 ) )
                                                           : ( ( sbSize == 4 ) ? sbSize * sbSize : 48 );
#else
      int lfnstCoeffNum = (sbSize == 4) ? sbSize * sbSize : 48;
#endif

      const ScanElement *scanPtr = scan;

      for (y = 0; y < lfnstCoeffNum; y++)
      {
        coeffTemp[scanPtr->idx] = *lfnstTemp++;
        scanPtr++;
      }
    }
  }
}


void TrQuant::invTransformNxN( TransformUnit &tu, const ComponentID &compID, PelBuf &pResi, const QpParam &cQP )
{
  const CompArea &area    = tu.blocks[compID];
  const uint32_t uiWidth      = area.width;
  const uint32_t uiHeight     = area.height;

  CHECK( uiWidth > tu.cs->sps->getMaxTbSize() || uiHeight > tu.cs->sps->getMaxTbSize(), "Maximal allowed transformation size exceeded!" );
  CoeffBuf tempCoeff = CoeffBuf(m_tempCoeff, area);
  xDeQuant(tu, tempCoeff, compID, cQP);

  DTRACE_COEFF_BUF(D_TCOEFF, tempCoeff, tu, tu.cu->predMode, compID);

  if (CU::isLfnstEnabled(*tu.cu))
  {
    xInvLfnst(tu, compID);
  }

  if (tu.mtsIdx[compID] == MtsType::SKIP)
  {
    xITransformSkip(tempCoeff, pResi, tu, compID);
  }
  else
  {
    xIT(tu, compID, tempCoeff, pResi);
  }

  //DTRACE_BLOCK_COEFF(tu.getCoeffs(compID), tu, tu.cu->predMode, compID);
  DTRACE_PEL_BUF( D_RESIDUALS, pResi, tu, tu.cu->predMode, compID);
}

std::pair<int64_t,int64_t> TrQuant::fwdTransformICT( const TransformUnit &tu, const PelBuf &resCb, const PelBuf &resCr, PelBuf &resC1, PelBuf &resC2, int jointCbCr )
{
  CHECK( Size(resCb) != Size(resCr), "resCb and resCr have different sizes" );
  CHECK( Size(resCb) != Size(resC1), "resCb and resC1 have different sizes" );
  CHECK( Size(resCb) != Size(resC2), "resCb and resC2 have different sizes" );
  return (*m_fwdICT[ TU::getICTMode(tu, jointCbCr) ])( resCb, resCr, resC1, resC2 );
}

void TrQuant::invTransformICT( const TransformUnit &tu, PelBuf &resCb, PelBuf &resCr )
{
  CHECK( Size(resCb) != Size(resCr), "resCb and resCr have different sizes" );
  (*m_invICT[ TU::getICTMode(tu) ])( resCb, resCr );
}

void TrQuant::selectICTCandidates(const TransformUnit &tu, CompStorage *resCb, CompStorage *resCr,
                                  CbfMaskList &cbfMasksToTest)
{
  CHECK( !resCb[0].valid() || !resCr[0].valid(), "standard components are not valid" );

  cbfMasksToTest.clear();

  if( !CU::isIntra( *tu.cu ) )
  {
    int cbfMask = CBF_MASK_CBCR;
    resCb[cbfMask].create( tu.blocks[COMPONENT_Cb] );
    resCr[cbfMask].create( tu.blocks[COMPONENT_Cr] );
    fwdTransformICT(tu, resCb[0], resCr[0], resCb[cbfMask], resCr[cbfMask], cbfMask);
    cbfMasksToTest.push_back( cbfMask );
    return;
  }

  std::pair<int64_t,int64_t> pairDist[4];
  for( int cbfMask = 0; cbfMask < 4; cbfMask++ )
  {
    if( cbfMask )
    {
      CHECK( resCb[cbfMask].valid() || resCr[cbfMask].valid(), "target components for cbfMask=" << cbfMask << " are already present" );
      resCb[cbfMask].create( tu.blocks[COMPONENT_Cb] );
      resCr[cbfMask].create( tu.blocks[COMPONENT_Cr] );
    }
    pairDist[cbfMask] = fwdTransformICT( tu, resCb[0], resCr[0], resCb[cbfMask], resCr[cbfMask], cbfMask );
  }

  int64_t minDist1  = std::min<int64_t>( pairDist[0].first, pairDist[0].second );
  int64_t minDist2  = std::numeric_limits<int64_t>::max();
  int     cbfMask1  = 0;
  int     cbfMask2  = 0;
  for (int cbfMask: { CBF_MASK_CB, CBF_MASK_CR, CBF_MASK_CBCR })
  {
    if( pairDist[cbfMask].first < minDist1 )
    {
      cbfMask2  = cbfMask1; minDist2  = minDist1;
      cbfMask1  = cbfMask;  minDist1  = pairDist[cbfMask1].first;
    }
    else if( pairDist[cbfMask].first < minDist2 )
    {
      cbfMask2  = cbfMask;  minDist2  = pairDist[cbfMask2].first;
    }
  }
  if( cbfMask1 )
  {
    cbfMasksToTest.push_back( cbfMask1 );
  }
  if( cbfMask2 && ( ( minDist2 < (9*minDist1)/8 ) || ( !cbfMask1 && minDist2 < (3*minDist1)/2 ) ) )
  {
    cbfMasksToTest.push_back( cbfMask2 );
  }
}



// ------------------------------------------------------------------------------------------------
// Logical transform
// ------------------------------------------------------------------------------------------------

void TrQuant::getTrTypes(const TransformUnit tu, const ComponentID compID, TransType &trTypeHor, TransType &trTypeVer)
{
  const bool isExplicitMts = (CU::isIntra(*tu.cu) ? tu.cs->sps->getExplicitMtsIntraEnabled()
                                                  : tu.cs->sps->getExplicitMtsInterEnabled() && CU::isInter(*tu.cu))
                             && isLuma(compID);
  const bool isImplicitMts = CU::isIntra(*tu.cu) && tu.cs->sps->getImplicitMtsIntraEnabled() && isLuma(compID)
                             && tu.cu->lfnstIdx == 0
#if !JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
                             && tu.cu->mipFlag == 0
#endif
                             ;
  const bool isSbt = CU::isInter(*tu.cu) && tu.cu->sbtInfo && isLuma(compID);

  trTypeHor = TransType::DCT2;
  trTypeVer = TransType::DCT2;

#if JVET_AI0050_SBT_LFNST
  if (isSbt && tu.cu->lfnstIdx)
  {
    return;
  }
#endif
  if (!tu.cs->sps->getMtsEnabled())
  {
    return;
  }

#if INTRA_TMP
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
  if (isImplicitMts)
#else
  if (isImplicitMts || tu.cu->tmpFlag)
#endif
#else
  if (isImplicitMts)
#endif
  {
    int  width = tu.blocks[compID].width;
    int  height = tu.blocks[compID].height;
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (width < 4 || height < 4)
    {
      bool widthDstOk = width >= 4 && width <= 16;
      bool heightDstOk = height >= 4 && height <= 16;

      if (widthDstOk)
      {
        trTypeHor = TransType::DST7;
      }
      if (heightDstOk)
      {
        trTypeVer = TransType::DST7;
      }
      return;
    }

    int             intraBlMode = 0;
    const CompArea &area = tu.blocks[compID];
    if (tu.cu->mipFlag)
    {
      intraBlMode = 2;
    }
#if DIMD
    else if (tu.cu->dimdFlag)
    {
      intraBlMode = 0;
    }
#endif
#if TIMD
    else if (tu.cu->timdFlag)
    {
      intraBlMode = 1;
    }
#endif
#if INTRA_TMP
    else if (tu.cu->tmpFlag)  
    {
      intraBlMode = 3;
    }
#endif
#if SGPM
    else if (tu.cu->sgpmFlag)
    {
      intraBlMode = 4;
    }
#endif
#if EIP
    else if (tu.cu->eipFlag)
    {
      intraBlMode = 5;
    }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
    else if (PU::getFinalIntraMode(*tu.cs->getPU(area.pos(), toChannelType(compID)), toChannelType(compID)) == PNN_IDX)
    {
      intraBlMode = 6;
    }
#endif
    else
    {
      int predMode = PU::getFinalIntraMode(*tu.cs->getPU(area.pos(), toChannelType(compID)), toChannelType(compID));
#if TMRL
      if (tu.cu->tmrlFlag)
      {
        predMode = MAP131TO67(predMode);
      }
#endif
      predMode = PU::getWideAngle(tu, (uint32_t)predMode, compID);
      CHECK(predMode < -(NUM_EXT_LUMA_MODE >> 1) || predMode >= NUM_LUMA_MODE + (NUM_EXT_LUMA_MODE >> 1),
        "luma mode out of range");

#if JVET_AC0105_DIRECTIONAL_PLANAR
      if (predMode == PLANAR_IDX)
      {
        if (tu.cu->plIdx == PlanarMode::PLANAR_VER)
        {
          predMode = HOR_IDX;
        }
        else if (tu.cu->plIdx == PlanarMode::PLANAR_HOR)
        {
          predMode = VER_IDX;
        }
      }
#endif
      int     modeImplicit = predMode < 0 ? predMode + NUM_LUMA_MODE
        : predMode >= NUM_LUMA_MODE ? predMode - NUM_LUMA_MODE + 2
        : predMode;
      int     modeIdx = modeImplicit > DIA_IDX ? (NUM_LUMA_MODE + 1 - modeImplicit) : modeImplicit;
      bool    isTrTransposed = modeImplicit > DIA_IDX ? true : false;
      uint8_t nSzIdxW = std::min(3, (floorLog2(width) - 2));
      uint8_t nSzIdxH = std::min(3, (floorLog2(height) - 2));
      uint8_t nSzIdx = isTrTransposed ? (nSzIdxH * 4 + nSzIdxW) : (nSzIdxW * 4 + nSzIdxH);
      int     nTrType = g_aucImplicitToTrSet[nSzIdx][modeIdx];

      trTypeHor = g_aucImplicitTrIdxToTr[nTrType][isTrTransposed ? 1 : 0];
      trTypeVer = g_aucImplicitTrIdxToTr[nTrType][isTrTransposed ? 0 : 1];

      return;
    }

    int  predMode = tu.intraDirStat.first;
    int  predModeSecond = tu.intraDirStat.second;
    int  idxMap[18] = { 0, 1, 2, 3, -1, 4, 5, 6, -1, -1, 7, 8, -1, -1, -1, 9, 10, 11 };
    bool blockSym = (height > width);
    bool predModeSym = blockSym && predMode > 1;
    int  log2BlockWidth = floorLog2(blockSym ? height : width) - 2;
    int  log2BlockHeight = floorLog2(blockSym ? width : height) - 2;
    int  blIndSize;
    if (log2BlockWidth < 4 && log2BlockHeight < 4)
    {
      blIndSize = log2BlockHeight * 4 + log2BlockWidth;
    }
    else
    {
      blIndSize = 16 + (log2BlockWidth - 4);
    }
    blIndSize = idxMap[blIndSize];
    int predModeDiff, temp = abs(predMode - predModeSecond);
    if (temp <= 8)
    {
      predModeDiff = 0;
    }
    else if (temp <= 16)
    {
      predModeDiff = 1;
    }
    else
    {
      predModeDiff = 2;
    }
    int TrIdx = 0;
    switch (intraBlMode)
    {
    case 0: TrIdx = g_aucIpmToTrSetModDimd[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    case 1: TrIdx = g_aucIpmToTrSetModTimd[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    case 2: TrIdx = g_aucIpmToTrSetModMip[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    case 3: TrIdx = g_aucIpmToTrSetModTmp[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    case 4: TrIdx = g_aucIpmToTrSetModSgpm[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    case 5: TrIdx = g_aucIpmToTrSetModEip[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    case 6: TrIdx = g_aucIpmToTrSetModPnn[predModeDiff][blIndSize][predModeSym ? 34 * 2 - predMode : predMode]; break;
    default:
      CHECK(true, "Invalid ImplicitMTS Transform set!");
      break;
    }
    trTypeVer = (blockSym || predModeSym) ? static_cast<TransType>(TrIdx / 6) : static_cast<TransType>(TrIdx % 6);
    trTypeHor = (blockSym || predModeSym) ? static_cast<TransType>(TrIdx % 6) : static_cast<TransType>(TrIdx / 6);
    return;
#else
    bool widthDstOk = width >= 4 && width <= 16;
    bool heightDstOk = height >= 4 && height <= 16;

    if (widthDstOk)
    {
      trTypeHor = TransType::DST7;
    }
    if (heightDstOk)
    {
      trTypeVer = TransType::DST7;
    }
    return;
#endif
  }


  if (isSbt)
  {
    uint8_t sbtIdx = tu.cu->getSbtIdx();
    uint8_t sbtPos = tu.cu->getSbtPos();

#if JVET_AJ0260_SBT_CORNER_MODE
    if( sbtIdx == SBT_QUAD || sbtIdx == SBT_QUARTER )
    {
      if( tu.lwidth() > MTS_INTER_MAX_CU_SIZE || tu.lheight() > MTS_INTER_MAX_CU_SIZE )
      {
        trTypeHor = trTypeVer = TransType::DCT2;
      }
      else if( sbtPos == 0 )
      {
        trTypeHor = TransType::DCT8;
        trTypeVer = TransType::DCT8;
      }
      else if( sbtPos == 1 )
      {
        trTypeHor = TransType::DST7;
        trTypeVer = TransType::DCT8;
      }
      else if( sbtPos == 2 )
      {
        trTypeHor = TransType::DCT8;
        trTypeVer = TransType::DST7;
      }
      else if( sbtPos == 3 )
      {
        trTypeHor = TransType::DST7;
        trTypeVer = TransType::DST7;
      }
      else
      {
        CHECK( true, "Wrong SBT QUAD position" );
      }
    }
    else
#endif
    if( sbtIdx == SBT_VER_HALF || sbtIdx == SBT_VER_QUAD )
    {
      CHECKD( tu.lwidth() > MTS_INTER_MAX_CU_SIZE, "Unsupported width" );

      if( tu.lheight() > MTS_INTER_MAX_CU_SIZE )
      {
        trTypeHor = trTypeVer = TransType::DCT2;
      }
      else
      {
        if (sbtPos == SBT_POS0)
        {
          trTypeHor = TransType::DCT8;
          trTypeVer = TransType::DST7;
        }
        else
        {
          trTypeHor = TransType::DST7;
          trTypeVer = TransType::DST7;
        }
      }
    }
    else
    {
      CHECKD( tu.lheight() > MTS_INTER_MAX_CU_SIZE, "Unsupported height" );

      if( tu.lwidth() > MTS_INTER_MAX_CU_SIZE )
      {
        trTypeHor = trTypeVer = TransType::DCT2;
      }
      else
      {
        if (sbtPos == SBT_POS0)
        {
          trTypeHor = TransType::DST7;
          trTypeVer = TransType::DCT8;
        }
        else
        {
          trTypeHor = TransType::DST7;
          trTypeVer = TransType::DST7;
        }
      }
    }
    return;
  }

  if (isExplicitMts)
  {
#if JVET_W0103_INTRA_MTS
    if (tu.mtsIdx[compID] > MtsType::SKIP && CU::isIntra(*tu.cu))
    {
      CHECK(compID != COMPONENT_Y, " MTS activated for chroma");
      uint32_t width = tu.blocks[compID].width;
      uint32_t height = tu.blocks[compID].height;
      int TrIdx = (tu.mtsIdx[compID] - MtsType::DST7_DST7);
      CHECK(width < 4 || height < 4, "width < 4 || height < 4 for MTS");
      uint8_t nSzIdxW = std::min(3, (floorLog2(width) - 2));
      uint8_t nSzIdxH = std::min(3, (floorLog2(height) - 2));
      const CompArea& area = tu.blocks[compID];
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST
      int predMode;
      if (tu.cu->tmpFlag)
      {
        predMode = tu.cu->intraTmpDimdMode;
      }
      else
      {
        predMode = PU::getFinalIntraMode(*tu.cs->getPU(area.pos(), toChannelType(compID)), toChannelType(compID));
      }
#else
      int predMode = PU::getFinalIntraMode(*tu.cs->getPU(area.pos(), toChannelType(compID)), toChannelType(compID));
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
      if (predMode == PNN_IDX)
      {
        const ComponentID compIdEffective = !isLuma(compID) && tu.jointCbCr ? COMPONENT_Cb : compID;
        predMode = (tu.cu)->indicesRepresentationPnn[compIdEffective][0];
      }
#endif
#if TIMD
      if (tu.cu->timdFlag && compID == COMPONENT_Y)
      {
        predMode = MAP131TO67(predMode);
      }
#endif
#if EIP
      if (tu.cu->eipFlag && compID == COMPONENT_Y)
      {
        predMode = tu.cu->eipModel.eipDimdMode;
      }
#endif
#if SGPM
      if (tu.cu->sgpmFlag)
      {
#if RSGPM
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        predMode = PU::isRegressionSgpm(*tu.cs->getPU(area.pos(), toChannelType(compID))) ? tu.cu->sgpmDimdMode : g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[tu.cu->sgpmList[tu.cu->sgpmIdx].splitDir]].angleIdx];
#else
        predMode = PU::isRegressionSgpm(*tu.cs->getPU(area.pos(), toChannelType(compID))) ? tu.cu->sgpmDimdMode : g_geoAngle2IntraAng[g_geoParams[tu.cu->sgpmList[tu.cu->sgpmIdx].splitDir].angleIdx];
#endif
#else
#if JVET_AJ0107_GPM_SHAPE_ADAPT
        predMode = g_geoAngle2IntraAng[g_geoParams[g_sgpmSplitDir[tu.cu->sgpmList[tu.cu->sgpmIdx].splitDir]].angleIdx];
#else
        predMode = g_geoAngle2IntraAng[g_geoParams[tu.cu->sgpmList[tu.cu->sgpmIdx].splitDir].angleIdx];
#endif
#endif
      }
#endif
#if TMRL
      if (tu.cu->tmrlFlag && isLuma(compID))
      {
        predMode = MAP131TO67(predMode);
      }
#endif
      int ucMode;
      int nMdIdx;
      bool isTrTransposed = false;
      if (tu.cu->mipFlag) //MIP is treated as planar.
      {
        ucMode = 0;
        nMdIdx = 35;
        isTrTransposed = (tu.cs->getPU(area.pos(), toChannelType(compID)))->mipTransposedFlag;
      }
      else
      {
        ucMode = predMode; //"ucMode" is the signaled Mode.
        predMode = PU::getWideAngle(tu, (uint32_t)predMode, compID);
        if (predMode < -(NUM_EXT_LUMA_MODE >> 1) || predMode >= NUM_LUMA_MODE + (NUM_EXT_LUMA_MODE >> 1)) {
          std::cout << predMode << std::endl;
        }
        CHECK(predMode < -(NUM_EXT_LUMA_MODE >> 1) || predMode >= NUM_LUMA_MODE + (NUM_EXT_LUMA_MODE >> 1), "luma mode out of range");
        predMode = (predMode < 0) ? 2 : (predMode >= NUM_LUMA_MODE) ? 66 : predMode;
#if JVET_AC0105_DIRECTIONAL_PLANAR
        if (compID == COMPONENT_Y && predMode == PLANAR_IDX)
        {
          if (tu.cu->plIdx == PlanarMode::PLANAR_VER)
          {
            predMode = HOR_IDX;
          }
          else if (tu.cu->plIdx == PlanarMode::PLANAR_HOR)
          {
            predMode = VER_IDX;
          }
        }
#endif
        nMdIdx = predMode > DIA_IDX ? (NUM_LUMA_MODE + 1 - predMode) : predMode;
        isTrTransposed = (predMode > DIA_IDX) ? true : false;
      }
      uint8_t nSzIdx = isTrTransposed ? (nSzIdxH * 4 + nSzIdxW) : (nSzIdxW * 4 + nSzIdxH);
      CHECK(nSzIdx >= 16, "nSzIdx >= 16");
      CHECK(nMdIdx >= 36, "nMdIdx >= 36");
      uint8_t nTrSet = g_aucIpmToTrSet[nSzIdx][nMdIdx];
      CHECK(nTrSet >= 80, "nTrSet >= 80");
      trTypeVer = g_aucTrIdxToTr[g_aucTrSet[nTrSet][TrIdx]][predMode > DIA_IDX ? 1 : 0];
      trTypeHor = g_aucTrIdxToTr[g_aucTrSet[nTrSet][TrIdx]][predMode > DIA_IDX ? 0 : 1];
      predMode = ucMode; //to Check IDTR criteria, signaled mode should be used to check the difference
      if (TrIdx == 3 && width <= 16 && height <= 16)
      {
        if (abs(predMode - HOR_IDX) <= g_aiIdLut[floorLog2(width) - 2][floorLog2(height) - 2])
        {
          trTypeVer = TransType::IDTR;
        }
        if (abs(predMode - VER_IDX) <= g_aiIdLut[floorLog2(width) - 2][floorLog2(height) - 2])
        {
          trTypeHor = TransType::IDTR;
        }
      }
    }
    else
#endif
    if (tu.mtsIdx[compID] > MtsType::SKIP)
    {
      int indHor = (tu.mtsIdx[compID] - MtsType::DST7_DST7) & 1;
      int indVer = (tu.mtsIdx[compID] - MtsType::DST7_DST7) >> 1;
      trTypeHor  = indHor ? TransType::DCT8 : TransType::DST7;
      trTypeVer  = indVer ? TransType::DCT8 : TransType::DST7;
#if JVET_AA0133_INTER_MTS_OPT
      uint32_t width = tu.blocks[compID].width;
      uint32_t height = tu.blocks[compID].height;
      CHECK(width < 4 || height < 4, "width < 4 || height < 4 for KLT");
      if (width <= 16 && height <= 16)
      {
        trTypeHor = indHor ? TransType::KLT1 : TransType::KLT0;
        trTypeVer = indVer ? TransType::KLT1 : TransType::KLT0;
      }
#endif
    }
  }
}

void TrQuant::xT( const TransformUnit &tu, const ComponentID &compID, const CPelBuf &resi, CoeffBuf &dstCoeff, const int width, const int height )
{
  const unsigned maxLog2TrDynamicRange  = tu.cs->sps->getMaxLog2TrDynamicRange( toChannelType( compID ) );
  const unsigned bitDepth               = tu.cs->sps->getBitDepth(              toChannelType( compID ) );
  const int      TRANSFORM_MATRIX_SHIFT = g_transformMatrixShift[TRANSFORM_FORWARD];
  const uint32_t transformWidthIndex    = floorLog2(width ) - 1;  // nLog2WidthMinus1, since transform start from 2-point
  const uint32_t transformHeightIndex   = floorLog2(height) - 1;  // nLog2HeightMinus1, since transform start from 2-point

  auto trTypeHor = TransType::DCT2;
  auto trTypeVer = TransType::DCT2;

#if TIMD
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  if (tu.cu->timdMrg && !tu.cu->lfnstIdx && !tu.cs->sps->getImplicitMtsIntraEnabled())
#else
  if (tu.cu->timdMrg && !tu.cu->lfnstIdx)
#endif
  {
    // Timd-Mrg CUs inherit transform type from their cands
    int implicitDst7 = PU::canTimdMergeImplicitDst7(tu);
    trTypeHor = (implicitDst7 & 2) ? TransType::DST7 : tu.cu->timdMrgList[tu.cu->timdMrg - 1].trType[0];
    trTypeVer = (implicitDst7 & 1) ? TransType::DST7 : tu.cu->timdMrgList[tu.cu->timdMrg - 1].trType[1];
  }
  else
#endif
  {
    getTrTypes(tu, compID, trTypeHor, trTypeVer);
  }

#if TU_256
  int skipWidth  = std::max(width  - MAX_NONZERO_TU_SIZE, 0);
  int skipHeight = std::max(height - MAX_NONZERO_TU_SIZE, 0);
#else
  int skipWidth  = (trTypeHor != TransType::DCT2 && width == 32) ? 16 : std::max(width - MAX_NONZERO_TU_SIZE, 0);
  int skipHeight = (trTypeVer != TransType::DCT2 && height == 32) ? 16 : std::max(height - MAX_NONZERO_TU_SIZE, 0);
#endif

  bool skipApplied = CU::isLfnstEnabled(*tu.cu) && tu.cu->lfnstIdx;
#if JVET_AC0130_NSPT
  bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
  skipApplied &= !allowNspt;
#endif

  if (skipApplied)
  {
#if JVET_W0119_LFNST_EXTENSION
    if (width >= 16 && height >= 16)
    {
      skipWidth  = width  - 16;
      skipHeight = height - 16;
    }
    else
#endif
    if (width >= 8 && height >= 8)
    {
      skipWidth  = width  - 8;
      skipHeight = height - 8;
    }
    else if (width >= 4 && height >= 4)
    {
      skipWidth  = width  - 4;
      skipHeight = height - 4;
    }
  }

#if RExt__DECODER_DEBUG_TOOL_STATISTICS
  if (trTypeHor != TransType::DCT2)
  {
    CodingStatistics::IncrementStatisticTool( CodingStatisticsClassType{ STATS__TOOL_EMT, uint32_t( width ), uint32_t( height ), compID } );
  }
#endif

  alignas(MEMORY_ALIGN_DEF_SIZE) TCoeff block[MAX_TB_SIZEY * MAX_TB_SIZEY];

  const Pel *resiBuf    = resi.buf;
  const ptrdiff_t resiStride = resi.stride;

  for( int y = 0; y < height; y++ )
  {
    for( int x = 0; x < width; x++ )
    {
      block[( y * width ) + x] = resiBuf[( y * resiStride ) + x];
    }
  }

  dstCoeff.fill(0);   // c3a371ef: Fix Valgrind issues

  if( width > 1 && height > 1 ) // 2-D transform
  {
    const int      shift_1st              = ((floorLog2(width )) + bitDepth + TRANSFORM_MATRIX_SHIFT) - maxLog2TrDynamicRange + COM16_C806_TRANS_PREC;
    const int      shift_2nd              =  (floorLog2(height))            + TRANSFORM_MATRIX_SHIFT                          + COM16_C806_TRANS_PREC;
    CHECK( shift_1st < 0, "Negative shift" );
    CHECK( shift_2nd < 0, "Negative shift" );
    TCoeff *tmp = (TCoeff *) alloca(width * height * sizeof(TCoeff)); // GV TODO

#if JVET_AC0130_NSPT
    if( allowNspt && TU::isLfnstAppliedToComponent(tu, compID) )
    {
      xFwdNspt( tu, block, dstCoeff.buf, compID, shift_1st, shift_2nd, tu.cu->lfnstIdx );
    }
    else
    {
#endif
    m_fwdTx[trTypeHor][transformWidthIndex](block, tmp, shift_1st, height, 0, skipWidth);
    m_fwdTx[trTypeVer][transformHeightIndex](tmp, dstCoeff.buf, shift_2nd, width, skipWidth, skipHeight);
#if JVET_AC0130_NSPT
    }
#endif
  }
  else if( height == 1 ) //1-D horizontal transform
  {
    const int      shift              = ((floorLog2(width )) + bitDepth + TRANSFORM_MATRIX_SHIFT) - maxLog2TrDynamicRange + COM16_C806_TRANS_PREC;
    CHECK( shift < 0, "Negative shift" );
    CHECKD( ( transformWidthIndex < 0 ), "There is a problem with the width." );
    m_fwdTx[trTypeHor][transformWidthIndex](block, dstCoeff.buf, shift, 1, 0, skipWidth);
  }
  else   // if (width == 1) //1-D vertical transform
  {
    int shift = ( ( floorLog2(height) ) + bitDepth + TRANSFORM_MATRIX_SHIFT ) - maxLog2TrDynamicRange + COM16_C806_TRANS_PREC;
    CHECK( shift < 0, "Negative shift" );
    CHECKD( ( transformHeightIndex < 0 ), "There is a problem with the height." );
    m_fwdTx[trTypeVer][transformHeightIndex](block, dstCoeff.buf, shift, 1, 0, skipHeight);
  }
}

void TrQuant::xIT( const TransformUnit &tu, const ComponentID &compID, const CCoeffBuf &pCoeff, PelBuf &pResidual
#if SIGN_PREDICTION
  , bool forceNoSkip
#endif
)
{
  const int      width                  = pCoeff.width;
  const int      height                 = pCoeff.height;
  const unsigned maxLog2TrDynamicRange  = tu.cs->sps->getMaxLog2TrDynamicRange( toChannelType( compID ) );
  const unsigned bitDepth               = tu.cs->sps->getBitDepth(              toChannelType( compID ) );
  const int      TRANSFORM_MATRIX_SHIFT = g_transformMatrixShift[TRANSFORM_INVERSE];
  const TCoeff   clipMinimum            = -( 1 << maxLog2TrDynamicRange );
  const TCoeff   clipMaximum            =  ( 1 << maxLog2TrDynamicRange ) - 1;
  constexpr TCoeff   pelMinimum         = std::numeric_limits<Pel>::min();
  constexpr TCoeff   pelMaximum         = std::numeric_limits<Pel>::max();
  const uint32_t transformWidthIndex    = floorLog2(width ) - 1;                                // nLog2WidthMinus1, since transform start from 2-point
  const uint32_t transformHeightIndex   = floorLog2(height) - 1;                                // nLog2HeightMinus1, since transform start from 2-point

  auto trTypeHor = TransType::DCT2;
  auto trTypeVer = TransType::DCT2;

#if TIMD
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  if (tu.cu->timdMrg && !tu.cu->lfnstIdx && !tu.cs->sps->getImplicitMtsIntraEnabled())
#else
  if (tu.cu->timdMrg && !tu.cu->lfnstIdx)
#endif
  {
    // Timd-Mrg CUs inherit transform type from their cands
    int implicitDst7 = PU::canTimdMergeImplicitDst7(tu);
    trTypeHor = (implicitDst7 & 2) ? TransType::DST7 : tu.cu->timdMrgList[tu.cu->timdMrg - 1].trType[0];
    trTypeVer = (implicitDst7 & 1) ? TransType::DST7 : tu.cu->timdMrgList[tu.cu->timdMrg - 1].trType[1];
  }
  else
#endif
  {
    getTrTypes(tu, compID, trTypeHor, trTypeVer);
  }

#if TU_256
  int skipWidth  = std::max(width  - MAX_NONZERO_TU_SIZE, 0);
  int skipHeight = std::max(height - MAX_NONZERO_TU_SIZE, 0);
#else
  int skipWidth  = (trTypeHor != TransType::DCT2 && width == 32) ? 16 : std::max(width - MAX_NONZERO_TU_SIZE, 0);
  int skipHeight = (trTypeVer != TransType::DCT2 && height == 32) ? 16 : std::max(height - MAX_NONZERO_TU_SIZE, 0);
#endif

  bool skipApplied = CU::isLfnstEnabled(*tu.cu) && tu.cu->lfnstIdx;
#if JVET_AC0130_NSPT
  bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
  skipApplied &= !allowNspt;
#endif
#if SIGN_PREDICTION
  skipApplied &= !forceNoSkip;
#endif

  if (skipApplied)
  {
#if JVET_W0119_LFNST_EXTENSION
    if (width >= 16 && height >= 16)
    {
      skipWidth  = width  - 16;
      skipHeight = height - 16;
    }
    else
#endif
    if (width >= 8 && height >= 8)
    {
      skipWidth  = width  - 8;
      skipHeight = height - 8;
    }
    else if (width >= 4 && height >= 4)
    {
      skipWidth  = width  - 4;
      skipHeight = height - 4;
    }
  }

  TCoeff *block = ( TCoeff * ) alloca( width * height * sizeof( TCoeff ) );

  if( width > 1 && height > 1 ) //2-D transform
  {
    const int      shift_1st              =   TRANSFORM_MATRIX_SHIFT + 1 + COM16_C806_TRANS_PREC; // 1 has been added to shift_1st at the expense of shift_2nd
    const int      shift_2nd              = ( TRANSFORM_MATRIX_SHIFT + maxLog2TrDynamicRange - 1 ) - bitDepth + COM16_C806_TRANS_PREC;
    CHECK( shift_1st < 0, "Negative shift" );
    CHECK( shift_2nd < 0, "Negative shift" );
    TCoeff *tmp = ( TCoeff * ) alloca( width * height * sizeof( TCoeff ) );
#if JVET_AC0130_NSPT
    if( allowNspt && TU::isLfnstAppliedToComponent(tu, compID) )
    {
      xInvNspt( tu, pCoeff.buf, block, compID, shift_1st, shift_2nd, tu.cu->lfnstIdx );
    }
    else
    {
#endif
    m_invTx[trTypeVer][transformHeightIndex](pCoeff.buf, tmp, shift_1st, width, skipWidth, skipHeight, clipMinimum,
                                             clipMaximum);
    m_invTx[trTypeHor][transformWidthIndex](tmp, block, shift_2nd, height, 0, skipWidth, pelMinimum, pelMaximum);
#if JVET_AC0130_NSPT
    }
#endif
  }
  else if( width == 1 ) //1-D vertical transform
  {
    int shift = ( TRANSFORM_MATRIX_SHIFT + maxLog2TrDynamicRange - 1 ) - bitDepth + COM16_C806_TRANS_PREC;
    CHECK( shift < 0, "Negative shift" );
    CHECK( ( transformHeightIndex < 0 ), "There is a problem with the height." );
    m_invTx[trTypeVer][transformHeightIndex](pCoeff.buf, block, shift + 1, 1, 0, skipHeight, pelMinimum, pelMaximum);
  }
  else   // if(height == 1) //1-D horizontal transform
  {
    const int      shift              = ( TRANSFORM_MATRIX_SHIFT + maxLog2TrDynamicRange - 1 ) - bitDepth + COM16_C806_TRANS_PREC;
    CHECK( shift < 0, "Negative shift" );
    CHECK( ( transformWidthIndex < 0 ), "There is a problem with the width." );
    m_invTx[trTypeHor][transformWidthIndex](pCoeff.buf, block, shift + 1, 1, 0, skipWidth, pelMinimum, pelMaximum);
  }

  Pel *resiBuf    = pResidual.buf;
  ptrdiff_t resiStride = pResidual.stride;

  for( int y = 0; y < height; y++ )
  {
    for( int x = 0; x < width; x++ )
    {
      resiBuf[( y * resiStride ) + x] = Pel( block[( y * width ) + x] );
    }
  }
}

#if JVET_AC0130_NSPT
void TrQuant::xFwdNspt(const TransformUnit& tu, TCoeff* src, TCoeff* dst, const ComponentID compID, const int shift_1st,
                       const int shift_2nd, int lfnstIdx)
{
  const CompArea& area   = tu.blocks[compID];
  const uint32_t  width  = area.width;
  const uint32_t  height = area.height;

  const ScanElement* scan =
    g_scanOrder[SCAN_GROUPED_4x4][CoeffScanType::DIAG][gp_sizeIdxInfo->idxFrom(width)][gp_sizeIdxInfo->idxFrom(height)];
  uint32_t intraMode = TU::getFinalIntraModeForTransform(tu, compID
#if JVET_AK0217_INTRA_MTSS
    , m_secondGroup
#endif
  )
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    .first
#endif
    ;

  bool transposeFlag = getTransposeFlag(intraMode);

  TCoeff* nsptIn  = m_nsptTempInMatrix;
  TCoeff* nsptOut = m_nsptTempOutMatrix;

  if (transposeFlag)
  {
    TCoeff* srcTemp = src;
    for (int y = 0; y < height; y++)
    {
      TCoeff* nsptInTemp = nsptIn++;
      for (int x = 0; x < width; x++)
      {
        *nsptInTemp = *srcTemp++;
        nsptInTemp += height;
      }
    }
  }
  else   // transposeFlag = 0
  {
    ::memcpy(nsptIn, src, width * height * sizeof(TCoeff));
  }

  int     nsptIdx     = lfnstIdx - 1;
  uint8_t nsptSetIdx  = g_extLfnstLut[intraMode];
  int     zeroOutSize = getNsptMatrixDim(transposeFlag ? height : width, transposeFlag ? width : height);
#if INTRA_TRANS_ENC_OPT
  m_computeFwdNspt
#else
  computeFwdNspt
#endif
  (m_nsptTempInMatrix, m_nsptTempOutMatrix, nsptSetIdx, transposeFlag ? height : width,
                 transposeFlag ? width : height, shift_1st, shift_2nd, zeroOutSize, nsptIdx
#if NSPT_GROUPS
    , TU::getNsptGroup(tu, compID
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    )
#endif
  );

  int                nsptCoeffNum = getNsptMatrixDim(width, height);
  const ScanElement* scanPtr      = scan;

  for (int y = 0; y < nsptCoeffNum; y++)
  {
    dst[scanPtr->idx] = *nsptOut++;
    scanPtr++;
  }
}

void TrQuant::xInvNspt(const TransformUnit& tu, const TCoeff* src, TCoeff* dst, const ComponentID compID,
                       const int shift_1st, const int shift_2nd, int lfnstIdx)
{
  const int maxLog2TrDynamicRange = tu.cs->sps->getMaxLog2TrDynamicRange(toChannelType(compID));
  const CompArea& area   = tu.blocks[compID];
  const uint32_t  width  = area.width;
  const uint32_t  height = area.height;

  const ScanElement* scan =
    g_scanOrder[SCAN_GROUPED_4x4][CoeffScanType::DIAG][gp_sizeIdxInfo->idxFrom(width)][gp_sizeIdxInfo->idxFrom(height)];
  uint32_t intraMode = TU::getFinalIntraModeForTransform(tu, compID
#if JVET_AK0217_INTRA_MTSS
    , m_secondGroup
#endif
  )
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    .first
#endif
    ;

#if RExt__DECODER_DEBUG_TOOL_STATISTICS
  CodingStatistics::IncrementStatisticTool(CodingStatisticsClassType{ STATS__TOOL_LFNST, width, height, compID });
#endif
  bool    transposeFlag = getTransposeFlag(intraMode);
  TCoeff* invNsptIn     = m_nsptTempInMatrix;
  int     nsptCoeffNum  = getNsptMatrixDim(transposeFlag ? height : width, transposeFlag ? width : height);

  const ScanElement* scanPtr = scan;
  for (int i = 0; i < nsptCoeffNum; i++)
  {
    *invNsptIn++ = src[scanPtr->idx];
    scanPtr++;
  }

  int     nsptIdx     = lfnstIdx - 1;
  uint8_t nsptSetIdx  = g_extLfnstLut[intraMode];
  int     zeroOutSize = getNsptMatrixDim(transposeFlag ? height : width, transposeFlag ? width : height);
#if INTRA_TRANS_ENC_OPT
  m_computeInvNspt
#else
  computeInvNspt
#endif
  (m_nsptTempInMatrix, m_nsptTempOutMatrix, nsptSetIdx, transposeFlag ? height : width,
                 transposeFlag ? width : height, shift_1st, shift_2nd, maxLog2TrDynamicRange, zeroOutSize, nsptIdx
#if NSPT_GROUPS
    , TU::getNsptGroup(tu, compID
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    )
#endif
  );

  TCoeff* nsptOut = m_nsptTempOutMatrix;

  if (transposeFlag)
  {
    TCoeff* dstTemp = dst;
    for (int y = 0; y < height; y++)
    {
      TCoeff* nsptOutTemp = nsptOut++;
      for (int x = 0; x < width; x++)
      {
        *dstTemp++ = *nsptOutTemp;
        nsptOutTemp += height;
      }
    }
  }
  else
  {
    ::memcpy(dst, nsptOut, width * height * sizeof(TCoeff));
  }
}

#if NSPT_GROUPS
uint8_t TrQuant::getNsptKernelCluster(const uint32_t mode, const uint32_t width, const uint32_t height, int nsptIdx, int grpIdx)
{
  CHECK(grpIdx < 0 || grpIdx >= NUM_NSPT_BLOCK_TYPES, "grpIdx outside range");
  if (width == 4 && height == 4)
  {
    return g_grpNsptIdx4x4[mode][grpIdx][nsptIdx];
  }
  else if (width == 8 && height == 8)
  {
    return g_grpNsptIdx8x8[mode][grpIdx][nsptIdx];
  }
  else if (width == 4 && height == 8)
  {
    return g_grpNsptIdx4x8[mode][grpIdx][nsptIdx];
  }
  else if (width == 8 && height == 4)
  {
    return g_grpNsptIdx8x4[mode][grpIdx][nsptIdx];
  }
  else if (width == 4 && height == 16)
  {
    return g_grpNsptIdx4x16[mode][grpIdx][nsptIdx];
  }
  else if (width == 16 && height == 4)
  {
    return g_grpNsptIdx16x4[mode][grpIdx][nsptIdx];
  }
  else if (width == 8 && height == 16)
  {
    return g_grpNsptIdx8x16[mode][grpIdx][nsptIdx];
  }
  else if (width == 16 && height == 8)
  {
    return g_grpNsptIdx16x8[mode][grpIdx][nsptIdx];
  }
#if JVET_AE0086_LARGE_NSPT
  else if (width == 4 && height == 32)
  {
    return g_grpNsptIdx4x32[mode][grpIdx][nsptIdx];
  }
  else if (width == 32 && height == 4)
  {
    return g_grpNsptIdx32x4[mode][grpIdx][nsptIdx];
  }
  else if (width == 8 && height == 32)
  {
    return g_grpNsptIdx8x32[mode][grpIdx][nsptIdx];
  }
  else if (width == 32 && height == 8)
  {
    return g_grpNsptIdx32x8[mode][grpIdx][nsptIdx];
  }
#endif
  THROW("Unsupported block size");
  return 0;
}

const int8_t* TrQuant::getNsptMatrix(const uint32_t mode, const uint32_t width, const uint32_t height, int nsptIdx,
                                     int grpIdx)
{
  uint8_t       clusterIdx = TrQuant::getNsptKernelCluster(mode, width, height, nsptIdx, grpIdx);
  const int8_t* trMat      = g_grpNspt4x4[clusterIdx][0];
  if (width == 8 && height == 8)
  {
    trMat = g_grpNspt8x8[clusterIdx][0];
  }
  else if (width == 4 && height == 8)
  {
    trMat = g_grpNspt4x8[clusterIdx][0];
  }
  else if (width == 8 && height == 4)
  {
    trMat = g_grpNspt8x4[clusterIdx][0];
  }
  else if (width == 4 && height == 16)
  {
    trMat = g_grpNspt4x16[clusterIdx][0];
  }
  else if (width == 16 && height == 4)
  {
    trMat = g_grpNspt16x4[clusterIdx][0];
  }
  else if (width == 8 && height == 16)
  {
    trMat = g_grpNspt8x16[clusterIdx][0];
  }
  else if (width == 16 && height == 8)
  {
    trMat = g_grpNspt16x8[clusterIdx][0];
  }
#if JVET_AE0086_LARGE_NSPT
  else if (width == 4 && height == 32)
  {
    trMat = g_grpNspt4x32[clusterIdx][0];
  }
  else if (width == 32 && height == 4)
  {
    trMat = g_grpNspt32x4[clusterIdx][0];
  }
  else if (width == 8 && height == 32)
  {
    trMat = g_grpNspt8x32[clusterIdx][0];
  }
  else if (width == 32 && height == 8)
  {
    trMat = g_grpNspt32x8[clusterIdx][0];
  }
#endif
  return trMat;
}
#endif

const int8_t* TrQuant::getNsptMatrix(const uint32_t mode, const uint32_t width, const uint32_t height, int nsptIdx)
{
  const int8_t* trMat = g_regNspt4x4[mode][nsptIdx][0];
  if (width == 8 && height == 8)
  {
    trMat = g_regNspt8x8[mode][nsptIdx][0];
  }
  else if (width == 4 && height == 8)
  {
    trMat = g_regNspt4x8[mode][nsptIdx][0];
  }
  else if (width == 8 && height == 4)
  {
    trMat = g_regNspt8x4[mode][nsptIdx][0];
  }
  else if (width == 4 && height == 16)
  {
    trMat = g_regNspt4x16[mode][nsptIdx][0];
  }
  else if (width == 16 && height == 4)
  {
    trMat = g_regNspt16x4[mode][nsptIdx][0];
  }
  else if (width == 8 && height == 16)
  {
    trMat = g_regNspt8x16[mode][nsptIdx][0];
  }
  else if (width == 16 && height == 8)
  {
    trMat = g_regNspt16x8[mode][nsptIdx][0];
  }
#if JVET_AE0086_LARGE_NSPT
  else if (width == 4 && height == 32)
  {
    trMat = g_regNspt4x32[mode][nsptIdx][0];
  }
  else if (width == 32 && height == 4)
  {
    trMat = g_regNspt32x4[mode][nsptIdx][0];
  }
  else if (width == 8 && height == 32)
  {
    trMat = g_regNspt8x32[mode][nsptIdx][0];
  }
  else if (width == 32 && height == 8)
  {
    trMat = g_regNspt32x8[mode][nsptIdx][0];
  }
#endif
  return trMat;
}

void TrQuant::computeFwdNspt(TCoeff* src, TCoeff* dst, const uint32_t mode, const uint32_t width, const uint32_t height,
                             const int shift_1st, const int shift_2nd, int zeroOutSize, int nsptIdx
#if NSPT_GROUPS
  , int grpIdx
#endif
)
{
#if NSPT_GROUPS
  const int8_t* trMat = getNsptMatrix(mode, width, height, nsptIdx, grpIdx);
#else
  const int8_t* trMat = getNsptMatrix(mode, width, height, nsptIdx);
#endif

  int trSize = width * height;
  TCoeff  coef;
  TCoeff* out = dst;

  for (int j = 0; j < zeroOutSize; j++)
  {
    TCoeff* srcPtr = src;
    const int8_t* trMatTmp = trMat;
    coef                   = 0;
    for (int i = 0; i < trSize; i++)
    {
      coef += *srcPtr++ * *trMatTmp++;
    }

    int shift = shift_1st + shift_2nd - 7;
    int rnd   = 1 << (shift - 1);
    *out++    = (coef + rnd) >> shift;

    trMat += trSize;
  }

  std::fill_n(out, trSize - zeroOutSize, 0);
}

void TrQuant::computeInvNspt(TCoeff* src, TCoeff* dst, const uint32_t mode, const uint32_t width, const uint32_t height,
                             const int shift_1st, const int shift_2nd, const int maxLog2TrDynamicRange, int zeroOutSize,
                             int nsptIdx
#if NSPT_GROUPS
  , int grpIdx
#endif
)
{
  const TCoeff outputMinimum = -(1 << maxLog2TrDynamicRange);
  const TCoeff outputMaximum = (1 << maxLog2TrDynamicRange) - 1;

#if NSPT_GROUPS
  const int8_t* trMat = getNsptMatrix(mode, width, height, nsptIdx, grpIdx);
#else
  const int8_t* trMat = getNsptMatrix(mode, width, height, nsptIdx);
#endif

  int trSize = width * height;

  TCoeff  resi;
  TCoeff* out = dst;

  for (int j = 0; j < trSize; j++)
  {
    resi                   = 0;
    const int8_t* trMatTmp = trMat;
    TCoeff* srcPtr = src;

    for (int i = 0; i < zeroOutSize; i++)
    {
      resi += *srcPtr++ * *trMatTmp;
      trMatTmp += trSize;
    }

    int shift = shift_1st + shift_2nd - 7;
    int rnd   = 1 << (shift - 1);
    *out++ = Clip3<TCoeff>(outputMinimum, outputMaximum, (resi + rnd) >> shift);
    trMat++;
  }
}
#endif
#if INTRA_TRANS_ENC_OPT
void TrQuant::forwardLfnst(TCoeff* src, TCoeff*& dst, const int8_t*& trMat, const int trSize, const int zeroOutSize)
{
  for (int j = 0; j < zeroOutSize; j++)
  {
    TCoeff*          srcPtr = src;
    const int8_t* trMatTmp = trMat;
    TCoeff coef = 0;
    for (int i = 0; i < trSize; i++)
    {
      coef += *srcPtr++ * *trMatTmp++;
    }
    *dst++ = (coef + 64) >> 7;
    trMat += trSize;
  }
}

void TrQuant::inverseLfnst(TCoeff* src, TCoeff*  dst, const int8_t*  trMat, const int trSize, const int zeroOutSize, const TCoeff outputMinimum, const TCoeff outputMaximum)
{
  for (int j = 0; j < trSize; j++)
  {
    TCoeff resi = 0;
    const int8_t* trMatTmp = trMat;
    TCoeff*       srcPtr = src;
    for (int i = 0; i < zeroOutSize; i++)
    {
      resi += *srcPtr++ * *trMatTmp;
      trMatTmp += trSize;
    }
    *dst++ = Clip3<TCoeff>(outputMinimum, outputMaximum, (resi + 64) >> 7);
    trMat++;
  }
}
#endif

#if SIGN_PREDICTION
#if JVET_Y0141_SIGN_PRED_IMPROVE
int TrQuant::getLinearLfnstIdx(const TransformUnit& tu, const ComponentID compID)
{
  const uint32_t lfnstIdx    = tu.cu->lfnstIdx;
  CHECK(lfnstIdx == 0, "Function called for non-lfnst case");
  uint32_t intraMode = TU::getFinalIntraModeForTransform(tu, compID
#if JVET_AK0217_INTRA_MTSS
    , m_secondGroup
#endif
  )
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    .first
#endif
    ;
  bool transposeFlag = getTransposeFlag(intraMode);
  int  index         = lfnstIdx - 1;

  int result;
#if JVET_W0119_LFNST_EXTENSION
  const bool lfnstExtSig = CU::getUseLfnstExtSignaling(*tu.cu, compID);   // extended LFNST or NSPT
  if (lfnstExtSig)
  {
    uint32_t mode = g_extLfnstLut[intraMode];
    result        = (transposeFlag * 105) + (index * 35) + mode;
    CHECK(result < 0 || result > 209, "invalid index output");
  }
  else
#endif
  {
    uint32_t mode = g_vvcLfnstLut[intraMode];
    result        = (transposeFlag << 3) + (index << 2) + mode;
    CHECK(result < 0 || result > 15, "invalid index output");
  }
  return result;
}
#endif

void TrQuant::getPredictedSigns(
#if JVET_Y0141_SIGN_PRED_IMPROVE
        TransformUnit& tu,
#else
  const TransformUnit& tu,
#endif
  const ComponentID compID, static_vector<Position, SIGN_PRED_MAX_NUM> &predSignsXY)
{
  if( !TU::getUseSignPred( tu, compID ) )
  {
    return;
  }

  auto            bufQCoeffs      = tu.getCoeffs(compID);
  const TCoeff*   coeff           = bufQCoeffs.buf;
  const ptrdiff_t strideC         = bufQCoeffs.stride;
  CSignBuf        bufSigns        = tu.getCoeffSigns(compID);
  const SignType* signs           = bufSigns.buf;
  const ptrdiff_t strideS         = bufSigns.stride;

#if JVET_Y0141_SIGN_PRED_IMPROVE
  const CompArea& area     = tu.blocks[compID];
  const int       numCoeff = area.area();

  const SizeType     hsId = gp_sizeIdxInfo->idxFrom(area.width);
  const SizeType     vsId = gp_sizeIdxInfo->idxFrom(area.height);
  const ScanElement* scan = g_scanOrder[SCAN_GROUPED_4x4][CoeffScanType::DIAG][hsId][vsId];

  // Find last nonzero coefficient
  int lastScanIdx = -1;
  for (int scanIdx = numCoeff - 1; scanIdx >= 0; scanIdx--)
  {
    if (coeff[scan[scanIdx].idx])
    {
      lastScanIdx = scanIdx;
      break;
    }
  }
  // exit if all coefficients are 0
  if (lastScanIdx < 0)
  {
    return;
  }

  uint32_t   numAreaSigns = 0;

  const bool     lfnstEnabled    = TU::isLfnstAppliedToComponent(tu, compID);
  const uint32_t extAreaSize     = lfnstEnabled ? SIGN_PRED_FREQ_RANGE_LFNST : tu.cs->sps->getSignPredArea();
  const uint32_t signPredWidth   = std::min(tu.blocks[compID].width, extAreaSize);
  const uint32_t signPredHeight  = std::min(tu.blocks[compID].height, extAreaSize);
  const int32_t  maxNumPredSigns = lfnstEnabled ? std::min(SIGN_PRED_NUM_PRED_SIGN_LFNST, tu.cs->sps->getNumPredSigns()) 
                                                : tu.cs->sps->getNumPredSigns();
#else
  constexpr uint32_t signPredWidth   = SIGN_PRED_FREQ_RANGE;
  constexpr uint32_t signPredHeight  = SIGN_PRED_FREQ_RANGE;
  const     int32_t  maxNumPredSigns = tu.cs->sps->getNumPredSigns();
#endif

  for (PosType y = 0; y < signPredHeight; y++)
  {
    for (PosType x = 0; x < signPredWidth; x++)
    {
      if (coeff[x] != 0 && signs[x] != SignType::HIDDEN)
      {
#if JVET_Y0141_SIGN_PRED_IMPROVE
        // gather signs for non-zero positions
        m_signsBuf[numAreaSigns++] = coeff[x] < 0 ? 1 : 0;
#else
        // gather non-zero positions
        predSignsXY.push_back({ x, y });
        if (predSignsXY.size() >= maxNumPredSigns)
        {
          return;
        }
#endif
      }
    }
    coeff += strideC;
    signs += strideS;
  }

#if JVET_Y0141_SIGN_PRED_IMPROVE
  m_predSignsXYLevel.clear();
  const uint64_t stateTransTab = g_stateTransTab[tu.cs->slice->getDepQuantEnabledIdc()];

  coeff = bufQCoeffs.buf;
  signs = bufSigns.buf;
  int state = 0;
  for (int scanIdx = lastScanIdx; scanIdx >= 0; scanIdx--)
  {
    const auto&    scanData  = scan[scanIdx];
    const uint32_t rasterPos = scanData.idx;
    const TCoeff   level     = coeff[rasterPos];
    if (level != 0 && scanData.y < signPredHeight && scanData.x < signPredWidth)
    {
      if (signs[rasterPos] != SignType::HIDDEN)
      {
        Intermediate_Int qIdx = 2 * std::abs(level) - (state & 1);
        m_predSignsXYLevel.push_back({ scanData.x, scanData.y, qIdx });
      }
    }
    state = int((stateTransTab >> (4 * (2 * state + (level & 1)))) & 15);
  }
  if (!tu.cs->pcv->isEncoder)
  {
    CHECK(numAreaSigns != m_predSignsXYLevel.size(), "sign prediction number error");
  }
  std::stable_sort(m_predSignsXYLevel.begin(), m_predSignsXYLevel.end(), [](const PositionWithLevel& a, const PositionWithLevel& b) { return a.level > b.level; });

  IdxBuf bufSignsScanIdx = tu.getCoeffSignsScanIdx(compID);
  for (unsigned idx = 0; idx < m_predSignsXYLevel.size(); idx++)
  {
    const PositionWithLevel& pos = m_predSignsXYLevel[idx];
    bufSignsScanIdx.at(pos.x, pos.y) = idx;

    if (!tu.cs->pcv->isEncoder)
    {
      TCoeff& quantCoeff = bufQCoeffs.at(pos.x, pos.y);
      quantCoeff         = m_signsBuf[idx] ? -std::abs(quantCoeff) : std::abs(quantCoeff);
    }

    if (idx < maxNumPredSigns)
    {
      predSignsXY.push_back({ pos.x, pos.y });
    }
  }
#endif

  CHECK(predSignsXY.size() > maxNumPredSigns, "");
}

void TrQuant::predCoeffSigns(TransformUnit &tu, const ComponentID compID, const bool reshapeChroma)
{
  bool bIsJCCR = tu.jointCbCr && isChroma(compID);
  bool bJccrWithCr = bIsJCCR && !(tu.jointCbCr >> 1);
  ComponentID residCompID = bJccrWithCr ? COMPONENT_Cr : compID;
  constexpr int signPredShift = SIGN_PRED_RESIDUAL_BITS;
  constexpr int signPredOffset = 1 << (signPredShift - 1);
  if (!(TU::getUseSignPred(tu, residCompID) && (TU::getCbf(tu, compID) || bIsJCCR)))
  {
    return;
  }

  if( bIsJCCR && compID == COMPONENT_Cr )
  {
    return;
  }
  // For jointCbCr, even when there is only Cr, run loop for Cb, but use Cr instead. Do not use compID below therefore.

  static_vector<Position, SIGN_PRED_MAX_NUM> predSignsXY;
  getPredictedSigns(tu, residCompID, predSignsXY);
  int32_t numPredSigns = (int32_t) predSignsXY.size();
  if (!numPredSigns)
  {
    return;
  }

#if JVET_Y0141_SIGN_PRED_IMPROVE
  auto setCoeffSign = [](CoeffBuf& buff, const uint8_t* signBuf, const static_vector<Position, SIGN_PRED_MAX_NUM>& pos) -> void
  {
    for (int i = 0; i < pos.size(); ++i)
    {
      bool bit_value = signBuf[i];
      TCoeff &coeff = buff.at(pos[i]);
      coeff = bit_value ? -std::abs(coeff) : std::abs(coeff);
    }
  };
  auto extractCoeffSign = [](CoeffBuf &buff, uint8_t *signBuf, const static_vector<Position, SIGN_PRED_MAX_NUM> &pos) -> void
  {
    for (int i = 0; i < pos.size(); ++i)
    {
      uint8_t coeffSign = buff.at(pos[i]) < 0 ? 1 : 0;
      signBuf[i] = coeffSign;
    }
  };
#else
  auto setCoeffSign = [](CoeffBuf &buff, uint32_t signMask, const static_vector<Position, SIGN_PRED_MAX_NUM> &pos) -> void
  {
    for( int i = 0, j = (int)pos.size() - 1; i < pos.size(); ++i, j-- )
    {
      bool bit_value = ( signMask >> j ) & 0x1;
      TCoeff &coeff = buff.at( pos[i] );
      coeff = bit_value ? -std::abs( coeff ) : std::abs( coeff );
    }
  };
  auto extractCoeffSign = [](CoeffBuf &buff, const static_vector<Position, SIGN_PRED_MAX_NUM> &pos) -> uint32_t
  {
    uint32_t signMask = 0;
    for( int i = 0, j = (int)pos.size() - 1; i < pos.size(); ++i, j-- )
    {
      uint32_t coeffSign = buff.at( pos[i] ) < 0 ? 1 : 0;
      signMask |= coeffSign << j;
    }
    return signMask;
  };
#endif
  auto setCoeffSignPositive = [](CoeffBuf& buff, static_vector<Position, SIGN_PRED_MAX_NUM>& pos) -> void
  {
    for (int i = 0; i < pos.size(); ++i)
    {
      TCoeff& coeff = buff.at(pos[i]);
      if (coeff < 0)
      {
        coeff = -coeff;
      }
    }
  };

  auto createTemplate = [this, &tu, signPredShift](ComponentID comp, uint32_t width, uint32_t height, uint32_t mtsIdx) -> void
  {
    // This is the function used to generate template values. Pointers are stored in g_resiBorderTemplate
    TCoeff*  memCoeff    = new TCoeff[width * height];
    Pel*     memTmpResid = new Pel[width * height];
    CoeffBuf coeff(memCoeff, width, height);
    PelBuf   resi(memTmpResid, width, height);

    const uint32_t length = width + height;
#if JVET_Y0141_SIGN_PRED_IMPROVE
    const int spArea = tu.cs->sps->getSignPredArea();
    const int signPredWidth = std::min<int>(width, spArea);
    const int signPredHeight = std::min<int>(height, spArea);
#else
    constexpr int signPredWidth = SIGN_PRED_FREQ_RANGE;
    constexpr int signPredHeight = SIGN_PRED_FREQ_RANGE;
#endif
    TSignPredCoef*         pTemplate = new TSignPredCoef[length * signPredWidth * signPredHeight];
    AreaBuf<TSignPredCoef> templateBuf(pTemplate, length, signPredWidth * signPredHeight);
    TSignPredCoef* templ = templateBuf.buf;

    for (int j = 0; j < signPredWidth * signPredHeight; ++j)
    {
      coeff.fill(0);
      Position curr((j % signPredWidth), (j / signPredWidth));
      coeff.at(curr) = 1 << signPredShift;

      // GV: can be done more lightweight
      xIT( tu, comp, coeff, resi, true);

      Pel* pelResi = resi.bufAt(0, height - 1);

      for (uint32_t i = 0; i < height; i++)
      {
        if (!std::is_same<Pel, TSignPredCoef>::value)
        {
          Check3<Pel>(std::numeric_limits<TSignPredCoef>::min(), std::numeric_limits<TSignPredCoef>::max(), *pelResi);
        }
        templ[i] = (TSignPredCoef) *pelResi;
        pelResi -= resi.stride;
      }

      pelResi = resi.buf;

      for (uint32_t i = 0; i < width; i++)
      {
        if (!std::is_same<Pel, TSignPredCoef>::value)
        {
          Check3<Pel>(std::numeric_limits<TSignPredCoef>::min(), std::numeric_limits<TSignPredCoef>::max(), pelResi[i]);
        }
        templ[i + height] = (TSignPredCoef) pelResi[i];
      }

      templ += templateBuf.stride;
    }

    int log2Width = floorLog2(width);
    int log2Height = floorLog2(height);
    g_resiBorderTemplate[log2Width-2][log2Height-2][mtsIdx] = templateBuf.buf;

    delete[] memCoeff;
    delete[] memTmpResid;
  };

#if JVET_Y0141_SIGN_PRED_IMPROVE
  auto createTemplateLfnst = [this, &tu, signPredShift](ComponentID comp, uint32_t width, uint32_t height, uint32_t lfnstIdx) -> void
  {
    // This is the function used to generate template values. Pointers are stored in g_resiBorderTemplateLfnst
    Pel      *memTmpResid = new Pel[width * height];
    CoeffBuf coeff(m_tempCoeff, width, height);
    PelBuf   resi(memTmpResid, width, height);

    const uint32_t length         = width + height;
    constexpr int  signPredHeight = SIGN_PRED_FREQ_RANGE_LFNST;
    constexpr int  signPredWidth  = SIGN_PRED_FREQ_RANGE_LFNST;

    TSignPredCoef*         pTemplate = new TSignPredCoef[length * signPredHeight * signPredWidth];
    AreaBuf<TSignPredCoef> templateBuf(pTemplate, length, signPredHeight * signPredWidth);
    TSignPredCoef*         templ = templateBuf.buf;

    for (int j = 0; j < signPredHeight * signPredWidth; ++j)
    {
      coeff.fill(0);
      Position curr((j % signPredWidth), (j / signPredWidth));
      coeff.at(curr) = 1 << signPredShift;

      xInvLfnst(tu, comp);
      xIT(tu, comp, coeff, resi);

      Pel* pelResi = resi.bufAt(0, height - 1);

      for (uint32_t i = 0; i < height; i++)
      {
        if (!std::is_same<Pel, TSignPredCoef>::value)
        {
          Check3<Pel>(std::numeric_limits<TSignPredCoef>::min(), std::numeric_limits<TSignPredCoef>::max(), *pelResi);
        }
        templ[i] = (TSignPredCoef) *pelResi;
        pelResi -= resi.stride;
      }

      pelResi = resi.buf;

      for (uint32_t i = 0; i < width; i++)
      {
        if (!std::is_same<Pel, TSignPredCoef>::value)
        {
          Check3<Pel>(std::numeric_limits<TSignPredCoef>::min(), std::numeric_limits<TSignPredCoef>::max(), pelResi[i]);
        }
        templ[i + height] = (TSignPredCoef) pelResi[i];
      }
      templ += templateBuf.stride;
    }

    int log2Width = floorLog2(width);
    int log2Height = floorLog2(height);
#if NSPT_GROUPS
    bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
    int  nsptBucketIdx = allowNspt ? TU::getNsptGroup(tu, comp
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    ) : 0;
    g_resiBorderTemplateLfnst[nsptBucketIdx][log2Width - 2][log2Height - 2][lfnstIdx] = templateBuf.buf;
#else
    g_resiBorderTemplateLfnst[log2Width - 2][log2Height - 2][lfnstIdx] = templateBuf.buf;
#endif

    delete[] memTmpResid;
  };
#endif

  CodingStructure& cs      = *tu.cs;
  PelBuf           recoBuf = cs.picture->getRecoBuf(tu.blocks[residCompID]);
  PelBuf           predBuf = cs.getPredBuf(tu.blocks[residCompID]);
  const uint32_t   width   = tu.blocks[residCompID].width;
  const uint32_t   height  = tu.blocks[residCompID].height;
  const uint32_t   length  = width + height;
  Pel              predResiBorder[2 * SIGN_PRED_MAX_BS];

  TU::predBorderResi(tu.blocks[residCompID], recoBuf, predBuf, residCompID, width, height, predResiBorder, (1 << (tu.cs->sps->getBitDepth(toChannelType(residCompID)) - 1)));

  int log2Width  = floorLog2(width);
  int log2Height = floorLog2(height);
  int actualTrIdx = 0;
#if JVET_Y0141_SIGN_PRED_IMPROVE
  int actualLfnstIdx = 0;
  bool lfnstEnabled = CU::isLfnstEnabled(*tu.cu) && TU::isLfnstAppliedToComponent(tu, residCompID);
  if (lfnstEnabled)
  {
    actualLfnstIdx = getLinearLfnstIdx(tu, residCompID);
#if NSPT_GROUPS
    bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
    int nsptBucketIdx = allowNspt ? TU::getNsptGroup(tu, compID
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    ) : 0;
    if (!g_resiBorderTemplateLfnst[nsptBucketIdx][log2Width - 2][log2Height - 2][actualLfnstIdx])
    {
      createTemplateLfnst(residCompID, width, height, actualLfnstIdx);
    }
#else
    if (!g_resiBorderTemplateLfnst[log2Width - 2][log2Height - 2][actualLfnstIdx])
    {
      createTemplateLfnst(residCompID, width, height, actualLfnstIdx);
    }
#endif
  }
  else // non-lfnst
#endif
  {
    TransType trHor, trVer;
#if TIMD
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
    if (tu.cu->timdMrg && !tu.cu->lfnstIdx && !tu.cs->sps->getImplicitMtsIntraEnabled())
#else
    if (tu.cu->timdMrg && !tu.cu->lfnstIdx)
#endif
    {
      // Timd-Mrg CUs inherit transform type from their cands
      int implicitDst7 = PU::canTimdMergeImplicitDst7(tu);
      trHor            = (implicitDst7 & 2) ? TransType::DST7 : tu.cu->timdMrgList[tu.cu->timdMrg - 1].trType[0];
      trVer            = (implicitDst7 & 1) ? TransType::DST7 : tu.cu->timdMrgList[tu.cu->timdMrg - 1].trType[1];
    }
    else
#endif
    {
      getTrTypes(tu, residCompID, trHor, trVer);
    }
    actualTrIdx = to_underlying(trHor) * to_underlying(TransType::NUM) + to_underlying(trVer);
    if (!g_resiBorderTemplate[log2Width - 2][log2Height - 2][actualTrIdx])
    {
      createTemplate(residCompID, width, height, actualTrIdx);
    }
  }

  CoeffBuf quantedCoeffBuff = tu.getCoeffs(residCompID);
#if JVET_Y0141_SIGN_PRED_IMPROVE
  extractCoeffSign(quantedCoeffBuff, m_signsBuf, predSignsXY);
#else
  uint32_t bufferSigns = extractCoeffSign(quantedCoeffBuff, predSignsXY);
#endif
  setCoeffSignPositive(quantedCoeffBuff, predSignsXY);

  const QpParam cQP(tu, residCompID);
  CoeffBuf bufTmpQuant = CoeffBuf(m_tempCoeff, tu.blocks[residCompID]);
  xDeQuant(tu, bufTmpQuant, residCompID, cQP);

#if JVET_Y0141_SIGN_PRED_IMPROVE
  setCoeffSign(quantedCoeffBuff, m_signsBuf, predSignsXY);
#else
  setCoeffSign(quantedCoeffBuff, bufferSigns, predSignsXY);
#endif

#if JVET_Y0141_SIGN_PRED_IMPROVE
  const uint32_t     spArea            = tu.cs->sps->getSignPredArea();
  const uint32_t     signPredWidth     = std::min(width, spArea);
  const uint32_t     signPredHeight    = std::min(height, spArea);
  constexpr uint32_t signPredWidthLfnst  = SIGN_PRED_FREQ_RANGE_LFNST;
  constexpr uint32_t signPredHeightLfnst = SIGN_PRED_FREQ_RANGE_LFNST;
#else
  constexpr uint32_t signPredWidth  = SIGN_PRED_FREQ_RANGE;
  constexpr uint32_t signPredHeight = SIGN_PRED_FREQ_RANGE;
#endif

  AreaBuf<const TSignPredCoef> templateNormalizedBuf;
#if JVET_Y0141_SIGN_PRED_IMPROVE
  if (lfnstEnabled)
  {
#if NSPT_GROUPS
    bool allowNspt = CU::isNsptAllowed(*tu.cu, width, height);
    int nsptBucketIdx = allowNspt ? TU::getNsptGroup(tu, compID
#if JVET_AK0217_INTRA_MTSS
      , m_secondGroup
#endif
    ) : 0;
    templateNormalizedBuf = { g_resiBorderTemplateLfnst[nsptBucketIdx][log2Width - 2][log2Height - 2][actualLfnstIdx], length, signPredWidthLfnst * signPredHeightLfnst };
#else
    templateNormalizedBuf = { g_resiBorderTemplateLfnst[log2Width - 2][log2Height - 2][actualLfnstIdx], length, signPredWidthLfnst * signPredHeightLfnst };
#endif
  }
  else
#endif
  {
    templateNormalizedBuf = { g_resiBorderTemplate[log2Width - 2][log2Height - 2][actualTrIdx], length, signPredWidth * signPredHeight };
  }

  Pel          signPredTemplate[SIGN_PRED_MAX_NUM * SIGN_PRED_MAX_BS * 2];
  PelBuf       templateBuf(signPredTemplate, SIGN_PRED_MAX_BS * 2, length, SIGN_PRED_MAX_NUM);

  const bool useLeft = tu.blocks[residCompID].x != 0 || tu.blocks[residCompID].y == 0;
  const bool useTop  = tu.blocks[residCompID].y != 0 || tu.blocks[residCompID].x == 0;
  const int  first   = useLeft ? 0 : height;
  const int  last    = useTop ? length : height;

  // Compute impact on template area of each coeff where sign is to be determined (multiply by the abs coef value)
  for (int predSignIdx = 0; predSignIdx < predSignsXY.size(); predSignIdx++)
  {
    const auto &xy = predSignsXY[predSignIdx];
#if JVET_Y0141_SIGN_PRED_IMPROVE
    int pos = lfnstEnabled ? xy.y * signPredWidthLfnst + xy.x : xy.y * signPredWidth + xy.x;
#else
    int pos = xy.y * signPredWidth + xy.x;
#endif
    const TSignPredCoef* templNorm = templateNormalizedBuf.bufAt(0, pos);
    const TCoeff coeffVal = bufTmpQuant.at( xy );
    Pel*         templ    = templateBuf.bufAt(0, predSignIdx);

#if JVET_Y0141_SIGN_PRED_IMPROVE
    CHECK(coeffVal <= 0, "coefficient value should be positive");
#else
    CHECK(coeffVal == 0, "coefficient value should be nonzero");
#endif
    for( int j = first; j < last; j++ )
    {
      templ[j] = (coeffVal * templNorm[j] + signPredOffset) >> signPredShift;
    }
  }

  PelBuf piResi(m_tempSignPredResid, width, height);
#if JVET_Y0141_SIGN_PRED_IMPROVE
  if (lfnstEnabled)
  {
    xInvLfnst(tu, residCompID);
  }
#endif
  xIT( tu, residCompID, bufTmpQuant, piResi );

  Pel*      pelResi    = piResi.buf;
  ptrdiff_t resiStride = piResi.stride;

  Pel  predResiTemplate[2 * SIGN_PRED_MAX_BS];
  Pel* resiTemplate = predResiTemplate + height;

  if (useTop)
  {
    for (int i = 0; i < width; i++)
    {
      resiTemplate[i] = pelResi[i];
    }
  }

  if (useLeft)
  {
    for (int i = 0; i < height; i++)
    {
      resiTemplate[-i-1] = *pelResi;
      pelResi += resiStride;
    }
  }

  if (reshapeChroma)
  {
    Check3<int>(0, std::numeric_limits<int16_t>::max(), tu.getChromaAdj());
  }
  int16_t chromaScale = reshapeChroma ? tu.getChromaAdj() : 0;
  Pel     maxVal      = reshapeChroma ? (1 << tu.cu->cs->slice->clpRng(residCompID).bd) - 1 : 0;
  uint32_t costs[1 << SIGN_PRED_MAX_NUM];

  // Modify the template for the sign configuration
  for (uint32_t idx = 0; idx < (1 << numPredSigns); idx++)
  {
    const uint32_t curSigns = idx ^ (idx >> 1);   // Gray code
    if (idx)
    {
      const uint32_t signXor      = idx & ~(idx - 1);                        // Inverted sign mask
      const int      predSignIdx  = numPredSigns - 1 - floorLog2(signXor);   // Inverted sign idx
      const bool     signModifyTo = (curSigns & signXor) != 0;
      Pel*           templ        = templateBuf.bufAt(0, predSignIdx);

      // Update template
      for (uint32_t i = first; i < last; i++)
      {
        predResiTemplate[i] += signModifyTo ? -templ[i] * 2 : templ[i] * 2;
      }
    }

    // Compute cost of modificiation
    uint32_t cost = 0;
    if (reshapeChroma)
    {
      for (uint32_t i = first; i < last; i++)
      {
        cost += abs(predResiBorder[i] - ScalePel(predResiTemplate[i], chromaScale, maxVal));
      }
    }
    else
    {
      for (uint32_t i = first; i < last; i++)
      {
        cost += abs(predResiBorder[i] - predResiTemplate[i]);
      }
    }
    costs[curSigns] = (cost << SIGN_PRED_MAX_NUM) | curSigns;
  }

  uint32_t  minIdx            = 0;
  uint32_t  base              = 0;
  bool      resiSign          = true;
  uint32_t  signMask          = 1 << numPredSigns;
  SignBuf   bufSigns          = tu.getCoeffSigns(residCompID);

  for (const Position& xyPos : predSignsXY)
  {
    // Find predicted sign value
    if( resiSign )
    {
      uint32_t minVal = ~0u;
      for (uint32_t idx = base; idx < base + signMask; idx++)
      {
        minVal = std::min(minVal, costs[idx]);
      }
      minIdx = minVal & ~(~0u << SIGN_PRED_MAX_NUM);
    }

    signMask >>= 1;
    const bool predSign = (minIdx & signMask) != 0;
    bool realSign;

    if( tu.cs->pcv->isEncoder )
    {
      realSign = quantedCoeffBuff.at(xyPos) < 0;
      resiSign = predSign ^ realSign;
    }
    else
    {
      resiSign = quantedCoeffBuff.at(xyPos) < 0;
      realSign = predSign ^ resiSign;
      if (predSign)
      {
        quantedCoeffBuff.at(xyPos) = -quantedCoeffBuff.at(xyPos);
      }
    }

    bufSigns.at( xyPos ) = predSign ? SignType::NEGATIVE : SignType::POSITIVE;

    if( realSign )
    {
      base += signMask;
    }
  }
}
#endif

/** Wrapper function between HM interface and core NxN transform skipping
 */
void TrQuant::xITransformSkip(const CCoeffBuf     &pCoeff,
                                    PelBuf        &pResidual,
                              const TransformUnit &tu,
                              const ComponentID   &compID)
{
  const CompArea &area      = tu.blocks[compID];
  const int width           = area.width;
  const int height          = area.height;

  for (uint32_t y = 0; y < height; y++)
  {
    for (uint32_t x = 0; x < width; x++)
    {
      pResidual.at(x, y) = Pel(pCoeff.at(x, y));
    }
  }
}

void TrQuant::xQuant(TransformUnit &tu, const ComponentID &compID, const CCoeffBuf &pSrc, TCoeff &absSum,
                     const QpParam &cQP, const Ctx &ctx)
{
  m_quant->quant(tu, compID, pSrc, absSum, cQP, ctx);
}

void TrQuant::transformNxN(TransformUnit &tu, const ComponentID &compID, const QpParam &cQP, TrModeList &trModes,
                           const int maxCand)
{
        CodingStructure &cs = *tu.cs;
  const CompArea &rect      = tu.blocks[compID];
  const uint32_t width      = rect.width;
  const uint32_t height     = rect.height;

  const CPelBuf  resiBuf    = cs.getResiBuf(rect);

  CHECK( cs.sps->getMaxTbSize() < width, "Unsupported transformation size" );

  int pos = 0;
  static_vector<TrCost, TrModeList::max_num_elements> trCosts;
#if TU_256
  const double facBB[] = { 1.2, 1.3, 1.3, 1.4, 1.5, 1.5, 1.5 };
#else
  const double facBB[] = { 1.2, 1.3, 1.3, 1.4, 1.5 };
#endif
  for (auto &it: trModes)
  {
    TU::setMtsLfnstParameters(tu, compID, it.first);
    CoeffBuf tempCoeff(m_mtsCoeffs[it.first], rect);

    if( tu.noResidual )
    {
      int sumAbs = 0;
      trCosts.push_back(TrCost(sumAbs, pos++));
      continue;
    }

    if (tu.mtsIdx[compID] == MtsType::SKIP)
    {
      xTransformSkip( tu, compID, resiBuf, tempCoeff.buf );
    }
    else
    {
      xT( tu, compID, resiBuf, tempCoeff, width, height );
    }
#if JVET_AG0061_INTER_LFNST_NSPT
    xFwdLfnst(tu, compID, true);
#endif

    TCoeff sumAbs = 0;
    for (int k = 0; k < width * height; k++)
    {
      sumAbs += abs(tempCoeff.buf[k]);
    }

    double scaleSAD=1.0;
    if (tu.mtsIdx[compID] == MtsType::SKIP && ((floorLog2(width) + floorLog2(height)) & 1) == 1)
    {
      scaleSAD=1.0/1.414213562; // compensate for not scaling transform skip coefficients by 1/sqrt(2)
    }
    if (tu.mtsIdx[compID] == MtsType::SKIP)
    {
      int trShift = getTransformShift(tu.cu->slice->getSPS()->getBitDepth(toChannelType(compID)), rect.size(),
                                      tu.cu->slice->getSPS()->getMaxLog2TrDynamicRange(toChannelType(compID)));
      scaleSAD *= pow(2, trShift);
    }

    trCosts.push_back(TrCost(int(std::min<double>(sumAbs * scaleSAD, std::numeric_limits<int>::max())), pos++));
  }
#if JVET_AA0133_INTER_MTS_OPT
#if JVET_AG0061_INTER_LFNST_NSPT
  if (CU::isInter(*tu.cu) && (tu.cu->mtsFlag || tu.cu->lfnstFlag) && compID == COMPONENT_Y)
#else
  if (CU::isInter(*tu.cu) && tu.cu->mtsFlag && compID == COMPONENT_Y)
#endif
  {
    std::stable_sort(trCosts.begin(), trCosts.end(), [](const TrCost  l, const TrCost r) {return l.first < r.first; });
    TrModeList trModesTemp;
    trModesTemp.resize(trModes.size());
    for (int i = 0; i < trModes.size(); i++)
    {
      trModesTemp[i] = trModes.at(i);
    }
    for (int i = 0; i < trModes.size(); i++)
    {
      int index = trCosts[i].second;
      trModes.at(i) = trModesTemp[index];
    }
    trModesTemp.resize(0);
    return;
  }
#endif
  const double fac   = facBB[std::max(0, floorLog2(std::max(width, height)) - 2)];
  const double thr   = fac * trCosts.begin()->first;
  const double thrTS = trCosts.begin()->first;

  int numTests = 0;
  for (auto &itC: trCosts)
  {
    const bool isTS   = trModes.at(itC.second).first == MtsType::SKIP;
    const bool testTr = itC.first <= (isTS ? thrTS : thr) && numTests <= maxCand;

    trModes.at(itC.second).second = testTr;
    numTests += testTr;
  }
}

void TrQuant::transformNxN(TransformUnit &tu, const ComponentID &compID, const QpParam &cQP, TCoeff &absSum,
                           const Ctx &ctx, const bool loadTr)
{
        CodingStructure &cs = *tu.cs;
  const CompArea &rect      = tu.blocks[compID];
  const uint32_t uiWidth        = rect.width;
  const uint32_t uiHeight       = rect.height;

  const CPelBuf resiBuf     = cs.getResiBuf(rect);

  if( tu.noResidual )
  {
    absSum = 0;
    TU::setCbfAtDepth(tu, compID, tu.depth, absSum > 0);
    return;
  }

  if (tu.cu->getBdpcmMode(compID) != BdpcmMode::NONE)
  {
    tu.mtsIdx[compID] = MtsType::SKIP;
  }

  absSum = 0;

  // transform and quantize
  CHECK(cs.sps->getMaxTbSize() < uiWidth, "Unsupported transformation size");
#if JVET_AG0061_INTER_LFNST_NSPT
#if JVET_AI0050_INTER_MTSS
    MtsType mtsType = tu.lfnstIdx[compID]
                        ? (tu.lfnstIntra[compID] ? MtsType::LFNST_SET1_IDX0 : MtsType::LFNST_SET0_IDX0) + (tu.lfnstIdx[compID] - 1)
                        : tu.mtsIdx[compID];
#else
    MtsType mtsType = tu.lfnstIdx[compID] ? MtsType::LFNST_SET0_IDX0 + (tu.lfnstIdx[compID] - 1) : tu.mtsIdx[compID];
#endif
#else
    MtsType mtsType = tu.mtsIdx[compID];
#endif
    CoeffBuf tempCoeff(loadTr ? m_mtsCoeffs[mtsType] : m_tempCoeff, rect);

  DTRACE_PEL_BUF(D_RESIDUALS, resiBuf, tu, tu.cu->predMode, compID);

  if (!loadTr)
  {
    if (tu.mtsIdx[compID] == MtsType::SKIP)
    {
      xTransformSkip(tu, compID, resiBuf, tempCoeff.buf);
    }
    else
    {
      xT(tu, compID, resiBuf, tempCoeff, uiWidth, uiHeight);
    }
  }

#if JVET_AG0061_INTER_LFNST_NSPT
  if (CU::isLfnstEnabled(*tu.cu) && !loadTr)
#else
  if (CU::isLfnstEnabled(*tu.cu))
#endif
  {
    xFwdLfnst(tu, compID, loadTr);
  }

  DTRACE_COEFF_BUF(D_TCOEFF, tempCoeff, tu, tu.cu->predMode, compID);

  xQuant(tu, compID, tempCoeff, absSum, cQP, ctx);

  DTRACE_COEFF_BUF(D_TCOEFF, tu.getCoeffs(compID), tu, tu.cu->predMode, compID);

  // set coded block flag (CBF)
  TU::setCbfAtDepth(tu, compID, tu.depth, absSum > 0);
}
#if JVET_W0103_INTRA_MTS
// does transform for MTS candidates and return absSum of unquant Coeffs.
uint64_t TrQuant::transformNxN(TransformUnit& tu)
{
  CHECK(!tu.cu->mtsFlag, "mtsFlag should be on for selection");
  CodingStructure &cs = *tu.cs;
  const CompArea &rect = tu.blocks[COMPONENT_Y];
  const uint32_t uiWidth = rect.width;
  const uint32_t uiHeight = rect.height;

  const CPelBuf resiBuf = cs.getResiBuf(rect);
  CoeffBuf tempCoeff(m_mtsCoeffs[tu.mtsIdx[0]], rect);
  xT(tu, COMPONENT_Y, resiBuf, tempCoeff, uiWidth, uiHeight);


  const TCoeff *dstCoeffBuf = tempCoeff.buf;
  const auto  dstCoeffStride = tempCoeff.stride;
  uint64_t coeffAbsSum = 0;

  for (int y = 0; y < uiHeight; y++)
  {
    for (int x = 0; x < uiWidth; x++)
    {
      coeffAbsSum += abs(dstCoeffBuf[(y * dstCoeffStride) + x]);
    }
  }
  return coeffAbsSum;
}
#endif

void TrQuant::xTransformSkip(const TransformUnit &tu, const ComponentID &compID, const CPelBuf &resi, TCoeff* psCoeff)
{
  const CompArea &rect = tu.blocks[compID];
  const uint32_t width = rect.width;
  const uint32_t height = rect.height;

  for (uint32_t y = 0, coefficientIndex = 0; y < height; y++)
  {
    for (uint32_t x = 0; x < width; x++, coefficientIndex++)
    {
      psCoeff[coefficientIndex] = TCoeff(resi.at(x, y));
    }
  }
}

//! \}
