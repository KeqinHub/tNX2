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

/** \file     Mv.h
    \brief    motion vector class (header)
*/

#ifndef __MV__
#define __MV__

#include "CommonDef.h"
#if JVET_AE0077_EXT_INTRATMP
#include <limits.h>
#endif
//! \ingroup CommonLib
//! \{

// ====================================================================================================================
// Class definition
// ====================================================================================================================

enum class MvPrecision : int
{
  FOUR      = -2,   // 4-pel
  ONE       = 0,    // 1-pel
  HALF      = 1,    // 1/2-pel
  QUARTER   = 2,    // 1/4-pel (the precision of regular MV difference signaling)
  SIXTEENTH = 4,    // 1/16-pel (the precision of internal MV)
  INTERNAL  = ONE + MV_FRACTIONAL_BITS_INTERNAL,
};

static inline constexpr int operator-(const MvPrecision &a, const MvPrecision &b)
{
  return to_underlying(a) - to_underlying(b);
}

/// basic motion vector class
class Mv
{
private:
  static const MvPrecision m_amvrPrecision[4];
  static const MvPrecision m_amvrPrecAffine[3];
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  static const MvPrecision m_amvrPrecIbc[4];
#else
  static const MvPrecision m_amvrPrecIbc[3];
#endif

public:
  int   hor;     ///< horizontal component of motion vector
  int   ver;     ///< vertical component of motion vector

  // ------------------------------------------------------------------------------------------------------------------
  // constructors
  // ------------------------------------------------------------------------------------------------------------------

  Mv(                    ) : hor( 0    ), ver( 0    ) {}
  Mv( int iHor, int iVer ) : hor( iHor ), ver( iVer ) {}

  // ------------------------------------------------------------------------------------------------------------------
  // set
  // ------------------------------------------------------------------------------------------------------------------

  void  set       ( int iHor, int iVer)     { hor = iHor;  ver = iVer; }
  void  setHor    ( int i )                 { hor = i;                 }
  void  setVer    ( int i )                 { ver = i;                 }
  void  setZero   ()                        { hor = ver = 0;           }

  // ------------------------------------------------------------------------------------------------------------------
  // get
  // ------------------------------------------------------------------------------------------------------------------

  int   getHor    () const { return hor;          }
  int   getVer    () const { return ver;          }
  int   getAbsHor () const { return abs( hor );   }
  int   getAbsVer () const { return abs( ver );   }
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  template <           int fracBits = (int)MvPrecision::INTERNAL> inline int   getTrHor ()                 const { return (hor >> (fracBits)) << (fracBits); }
  template <           int fracBits = (int)MvPrecision::INTERNAL> inline int   getTrVer ()                 const { return (ver >> (fracBits)) << (fracBits); }
  template <bool luma, int fracBits = (int)MvPrecision::INTERNAL> inline int   getTrHor (int chromaFormat) const { return luma || chromaFormat == (int)ChromaFormat::_444 ? getTrHor<fracBits>() : getTrHor<fracBits + 1>(); }
  template <bool luma, int fracBits = (int)MvPrecision::INTERNAL> inline int   getTrVer (int chromaFormat) const { return luma || chromaFormat != (int)ChromaFormat::_420 ? getTrVer<fracBits>() : getTrVer<fracBits + 1>(); }

private:
                       inline bool  isFracChromaMv420 ()                 const { return hor != getTrHor<(int)MvPrecision::INTERNAL + 1>() || ver != getTrVer<(int)MvPrecision::INTERNAL + 1>(); }
                       inline bool  isFracChromaMv422 ()                 const { return hor != getTrHor<(int)MvPrecision::INTERNAL + 1>() || ver != getTrVer<(int)MvPrecision::INTERNAL    >(); }
public:
                       inline bool  isFracMv          ()                 const { return hor != getTrHor<(int)MvPrecision::INTERNAL    >() || ver != getTrVer<(int)MvPrecision::INTERNAL    >(); }
  template <bool luma> inline int   isFracMv          (ChromaFormat fmt) const { return !luma && fmt == ChromaFormat::_420 ? isFracChromaMv420() : (!luma && fmt == ChromaFormat::_422 ? isFracChromaMv422() : isFracMv()); }
  template <bool luma> inline int   isFracMv          (int chromaFormat) const { return isFracMv<luma>((ChromaFormat)chromaFormat); }
#endif

  // ------------------------------------------------------------------------------------------------------------------
  // operations
  // ------------------------------------------------------------------------------------------------------------------

  const Mv& operator += (const Mv& _rcMv)
  {
    {
      Mv rcMv = _rcMv;

      hor += rcMv.hor;
      ver += rcMv.ver;
    }
    return  *this;
  }

  const Mv& operator-= (const Mv& _rcMv)
  {
    {
      Mv rcMv = _rcMv;

      hor -= rcMv.hor;
      ver -= rcMv.ver;
    }
    return  *this;
  }

  const Mv& operator<<= (const int i)
  {
    hor *= 1 << i;
    ver *= 1 << i;
    return  *this;
  }

  // NOTE: the right shift operator uses symmetric rounding
  const Mv& operator>>= ( const int i )
  {
    if (i > 0)
    {
      CHECKD(i > 30, "overflow in offset calculation");

      const int offset = 1 << i >> 1;

      hor = (hor + offset + (~hor >> 31)) >> i;
      ver = (ver + offset + (~ver >> 31)) >> i;
    }
    return  *this;
  }

  const Mv operator - ( const Mv& rcMv ) const
  {
    return Mv( hor - rcMv.hor, ver - rcMv.ver );
  }

  const Mv operator + ( const Mv& rcMv ) const
  {
    return Mv( hor + rcMv.hor, ver + rcMv.ver );
  }

  bool operator== ( const Mv& rcMv ) const
  {
    return ( hor == rcMv.hor && ver == rcMv.ver );
  }

  bool operator!= ( const Mv& rcMv ) const
  {
    return !( *this == rcMv );
  }

  Mv getScaledMv(const int scale) const
  {
    Mv mv(scale * hor, scale * ver);
    mv >>= 8;
    mv.clipToStorageBitDepth();
    return mv;
  }

  void changePrecision(const MvPrecision src, const MvPrecision dst)
  {
    const int shift = dst - src;
    if (shift >= 0)
    {
      *this <<= shift;
    }
    else
    {
      *this >>= -shift;
    }
  }

  void roundToPrecision(const MvPrecision& src, const MvPrecision& dst)
  {
    changePrecision(src, dst);
    changePrecision(dst, src);
  }

  // translational MV
  void changeTransPrecInternal2Amvr(const int amvr) { changePrecision(MvPrecision::INTERNAL, m_amvrPrecision[amvr]); }
  void changeTransPrecAmvr2Internal(const int amvr) { changePrecision(m_amvrPrecision[amvr], MvPrecision::INTERNAL); }
  void roundTransPrecInternal2Amvr(const int amvr) { roundToPrecision(MvPrecision::INTERNAL, m_amvrPrecision[amvr]); }

  // affine MV
  static double getAffineAmvrScale(int amvrIdx)
  {
    const int shift = m_amvrPrecAffine[amvrIdx] - MvPrecision::ONE;
    if (shift >= 0)
    {
      return 1.0 * (1 << shift);
    }
    else
    {
      return 1.0 / (1 << -shift);
    }
  };

  void changeAffinePrecInternal2Amvr(const int amvr) { changePrecision(MvPrecision::INTERNAL, m_amvrPrecAffine[amvr]); }
  void changeAffinePrecAmvr2Internal(const int amvr) { changePrecision(m_amvrPrecAffine[amvr], MvPrecision::INTERNAL); }
  void roundAffinePrecInternal2Amvr(const int amvr) { roundToPrecision(MvPrecision::INTERNAL, m_amvrPrecAffine[amvr]); }

  // IBC block vector
  void changeIbcPrecInternal2Amvr(const int amvr) { changePrecision(MvPrecision::INTERNAL, m_amvrPrecIbc[amvr]); }
  void changeIbcPrecAmvr2Internal(const int amvr) { changePrecision(m_amvrPrecIbc[amvr], MvPrecision::INTERNAL); }
  void roundIbcPrecInternal2Amvr(const int amvr) { roundToPrecision(MvPrecision::INTERNAL, m_amvrPrecIbc[amvr]); }
#if JVET_AC0104_IBC_BVD_PREDICTION
  static int getImvPrecShift(const uint8_t imv
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
                           , bool supportFracBv
#endif
  )
  {
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
    return supportFracBv ? (imv == IMV_OFF || imv == IMV_HPEL ? 0 : 2) : MvPrecision::FOUR == m_amvrPrecIbc[imv] ? 2 : 0;
#else
    return MvPrecision::FOUR == m_amvrPrecIbc[imv] ? 2 : 0;
#endif
  }

#endif
#if JVET_AA0070_RRIBC
  void regulateMv(int mvDirType)
  {
    if (mvDirType == 1)
    {
      ver = 0;
    }
    else if (mvDirType == 2)
    {
      hor = 0;
    }
  }
#endif
#if defined(TOOLS)
  inline bool const isSimilarMv(const Mv& tarMv, uint32_t thresh = 1)
  {
    return abs(hor - tarMv.hor) < (int)thresh && abs(ver - tarMv.ver) < (int)thresh;
  }
#endif

  Mv getSymmvdMv(const Mv& curMvPred, const Mv& tarMvPred)
  {
    return Mv(tarMvPred.hor - hor + curMvPred.hor, tarMvPred.ver - ver + curMvPred.ver);
  }

  bool isInRange() const { return hor >= MV_MIN && hor <= MV_MAX && ver >= MV_MIN && ver <= MV_MAX; }
  bool isInRangeDelta() const { return hor >= MVD_MIN && hor <= MVD_MAX && ver >= MVD_MIN && ver <= MVD_MAX; }

  void clipToStorageBitDepth()
  {
    hor = Clip3(MV_MIN, MV_MAX, hor);
    ver = Clip3(MV_MIN, MV_MAX, ver);
  }

  void foldToStorageBitDepth()
  {
    constexpr int MSB  = 1 << (MV_BITS - 1);
    constexpr int LSBS = MSB - 1;

    hor = (hor & LSBS) - (hor & MSB);
    ver = (ver & LSBS) - (ver & MSB);
  }

#if JVET_AC0104_IBC_BVD_PREDICTION
  bool isMvdPredApplicable() const
  {
    return (getAbsHor() + getAbsVer()) >= 1;
  }
  
  Mv getAbsMv() { return Mv(abs(hor), abs(ver)); }
#endif
};
#if JVET_AC0104_IBC_BVD_PREDICTION
struct MvdSuffixInfo
{
  static const int paramOfGolombCode = 1;
  unsigned horOffsetPrediction = 0;
  unsigned verOffsetPrediction = 0;

  int      horPrefix = -1;
  int      verPrefix = -1;

  int      iBinsInHorSuffix = -1;
  int      iBinsInVerSuffix = -1;

  int      horOffsetPredictionNumBins = -1;
  int      verOffsetPredictionNumBins = -1;

  int      horPrefixGroupStartValue = -1;
  int      verPrefixGroupStartValue = -1;

  bool     horEncodeSignInEP = false;
  bool     verEncodeSignInEP = false;

  int      horSignHypMatch = -1;
  int      verSignHypMatch = -1;
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
  bool     isFracBvEnabled = false;
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION 
  void initPrefixes(const Mv &mv, const int imv, const bool isInternalPrecision);

  void initSuffixesAndSigns(const Mv &mv, const int imv);

  void defineNumberOfPredictedBinsInSuffix(const int iHorPrefix, const int iVerPrefix, const uint8_t imv);
#endif

  static int getMaxSuffix(const int prefix, const int maxAbs, const int maxGroupStartValue)
  {
    if (maxAbs <= 0)
    {
      return -1;
    }
    const int maxPrefix = getPrefixLength(maxAbs - 1);
    return maxPrefix != prefix ? -1 : 1 + floorLog2(getSuffix(maxAbs - 1, maxGroupStartValue));
  }

  static unsigned int getSuffix(const int absVal, const int groupStartValue)
  {
    CHECK(absVal < 0, "Incorrect absVal in getSuffix()");
    int suffix = absVal - groupStartValue;
    return suffix;
  }

  static unsigned int getPrefixLength(int iSymbol)
  {
    if (iSymbol < 0)
    {
      return -1;
    }
    int param = BVD_CODING_GOLOMB_ORDER;
    while (iSymbol >= (unsigned)(1 << param))
    {
      iSymbol -= 1 << param;
      param++;
    }
    return param - 1; // "-1" is to compensate for separator
  }


  static unsigned     xGetGolombGroupMinValue(const int prefix)
  {
    CHECK(prefix < 0, "final_param < 0");
    const int golomb_param = BVD_CODING_GOLOMB_ORDER;
    return (1 << (prefix + golomb_param)) - 1 - ((1 << golomb_param) - 1);// (final_param > golomb_param + 1 ? ((1 << golomb_param) - 1) : 0);
  }
};
#endif


namespace std
{
  template<> struct hash<Mv>
  {
    size_t operator()(const Mv &value) const { return (((size_t) value.hor << 32) + value.ver); }
  };
};

extern void(*clipMv) ( Mv& rcMv, const struct Position& pos, const struct Size& size, const class SPS& sps, const class PPS& pps );
void clipMvInPic ( Mv& rcMv, const struct Position& pos, const struct Size& size, const class SPS& sps, const class PPS& pps );
void clipMvInSubpic ( Mv& rcMv, const struct Position& pos, const struct Size& size, const class SPS& sps, const class PPS& pps );

bool wrapClipMv( Mv& rcMv, const Position& pos,
                 const struct Size& size,
                 const SPS *sps
               , const PPS* pps
);

//! \}

#endif // __MV__
