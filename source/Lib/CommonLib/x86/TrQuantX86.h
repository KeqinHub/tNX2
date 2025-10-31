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

#include "../CommonDef.h"

#ifdef TARGET_SIMD_X86

#include <immintrin.h>
#include "CommonDefX86.h"
#include "../Rom.h"
#include "../TrQuant.h"

namespace SIMD::X86::TX
{
#if !RExt__HIGH_BIT_DEPTH_SUPPORT
// Number of elements in a SIMD register
static constexpr size_t NUM_ELEMENTS = sizeof(__m128i) / sizeof(TCoeff);
// Transform size in units of SIMD register
static constexpr size_t N(size_t TX_SIZE) { return TX_SIZE / NUM_ELEMENTS; }

// Reverse order of coefficients in SIMD register
static inline __m128i reverse32(__m128i x) { return _mm_shuffle_epi32(x, _MM_SHUFFLE(0, 1, 2, 3)); }

// Load coefficients into SIMD register
static inline __m128i loadCoeff(const TCoeff* p) { return _mm_loadu_si128((const __m128i*) p); }

// Load matrix coefficients into SIMD register and widen
static inline __m128i loadMatrixCoeff(const TMatrixCoeff* p)
{
  return _mm_cvtepi16_epi32(_mm_loadl_epi64((const __m128i*) p));
}

// Store coefficients into SIMD register
static inline void storeCoeff(const TCoeff* p, __m128i c) { _mm_storeu_si128((__m128i*) p, c); }

#if USE_AVX2
// Load matrix coefficients into SIMD register and widen
static inline __m256i loadMatrixCoeff2(const TMatrixCoeff* p)
{
  return _mm256_cvtepi16_epi32(_mm_loadu_si128((const __m128i*) p));
}

// Store coefficients into SIMD register
static inline void storeCoeff(const TCoeff* p, __m256i c) { _mm256_storeu_si256((__m256i*) p, c); }
#endif

//---------------------------------------------------------------------------------------------------------------------

namespace Fwd   // Forward transform functions
{
static constexpr size_t STEP = 4;

template<size_t TX_SIZE>
static inline void butterfly1(__m128i even[N(TX_SIZE)], __m128i odd[N(TX_SIZE)], const TCoeff* src)
{
  constexpr size_t M = N(TX_SIZE) / 2;

  for (int k = 0; k < M; k++)
  {
    const __m128i a = loadCoeff(src + NUM_ELEMENTS * k);
    const __m128i b = reverse32(loadCoeff(src + NUM_ELEMENTS * (2 * M - 1 - k)));
    even[k]         = _mm_add_epi32(a, b);
    odd[M + k]      = _mm_sub_epi32(a, b);
  }
}

template<size_t TX_SIZE, size_t D> static inline void butterfly(__m128i even[N(TX_SIZE)], __m128i odd[N(TX_SIZE)])
{
  constexpr size_t M = N(TX_SIZE) / D;

  if constexpr (M > 0)
  {
    for (size_t k = 0; k < M; k++)
    {
      __m128i a   = even[k];
      __m128i b   = reverse32(even[2 * M - 1 - k]);
      even[k]     = _mm_add_epi32(a, b);
      odd[M + k]  = _mm_sub_epi32(a, b);
    }
  }
}

template<size_t TX_SIZE, size_t D, bool FIRST>
static inline void mul(const TMatrixCoeff m[TX_SIZE][TX_SIZE], const __m128i* src, __m128i dst[TX_SIZE * STEP],
                       size_t numActiveRowsOut, size_t i, size_t numBatchRowsIn)
{
  constexpr size_t M = N(TX_SIZE) / D;

  if constexpr (M > 0)
  {
#if USE_AVX2
    if constexpr (M % 2 == 0)
    {
      for (size_t k = FIRST ? 0 : D / 2; k < numActiveRowsOut; k += D)
      {
        __m256i sum = _mm256_setzero_si256();

        for (size_t l = 0; l < M / 2; l++)
        {
          __m256i c = loadMatrixCoeff2(&m[k][2 * NUM_ELEMENTS * l]);
          __m256i x = _mm256_loadu_si256((const __m256i*) &src[(FIRST ? 0 : M) + 2 * l]);
          sum       = _mm256_add_epi32(sum, _mm256_mullo_epi32(c, x));
        }

        dst[k * numBatchRowsIn + i] = _mm_add_epi32(_mm256_castsi256_si128(sum), _mm256_extracti128_si256(sum, 1));
      }

      return;
    }
#endif
    for (size_t k = FIRST ? 0 : D / 2; k < numActiveRowsOut; k += D)
    {
      __m128i sum = _mm_setzero_si128();

      for (size_t l = 0; l < M; l++)
      {
        __m128i c = loadMatrixCoeff(&m[k][NUM_ELEMENTS * l]);
        sum       = _mm_add_epi32(sum, _mm_mullo_epi32(c, src[(FIRST ? 0 : M) + l]));
      }

      dst[k * numBatchRowsIn + i] = sum;
    }
  }
}

template<size_t TX_SIZE> static inline void store(const __m128i tmp[TX_SIZE * STEP], TCoeff* dst, ptrdiff_t dstStride,
                                                  size_t numBatchRowsIn, TCoeff add, int shift, size_t numActiveRowsOut)
{
  const int log2numBatchRowsIn = std::min((int) numBatchRowsIn - 1, 2);

  const size_t increment = 4 >> log2numBatchRowsIn;

  for (size_t k = 0; k < numActiveRowsOut << log2numBatchRowsIn >> 2; k++)
  {
    const __m128i* x     = tmp + STEP * k;
    const __m128i  x01   = _mm_add_epi32(_mm_unpacklo_epi32(x[0], x[1]), _mm_unpackhi_epi32(x[0], x[1]));
    const __m128i  x23   = _mm_add_epi32(_mm_unpacklo_epi32(x[2], x[3]), _mm_unpackhi_epi32(x[2], x[3]));
    const __m128i  x0123 = _mm_add_epi32(_mm_unpacklo_epi64(x01, x23), _mm_unpackhi_epi64(x01, x23));

    const __m128i y = _mm_sra_epi32(_mm_add_epi32(x0123, _mm_set1_epi32(add)), _mm_cvtsi32_si128(shift));

    storeCoeff(dst + k * increment * dstStride, y);
  }
}

template<size_t TX_SIZE> static inline void clear(size_t numRowsIn, size_t numActiveRowsIn, size_t numActiveRowsOut,
                                                  TCoeff* dst, ptrdiff_t dstStride)
{
  if (numRowsIn > numActiveRowsIn)
  {
    for (size_t j = 0; j < numActiveRowsOut; j++)
    {
      for (size_t k = numActiveRowsIn; k < numRowsIn; k += NUM_ELEMENTS)
      {
        storeCoeff(dst + j * dstStride + k, _mm_setzero_si128());
      }
    }
  }

  if (numActiveRowsOut < TX_SIZE)
  {
    for (size_t j = numActiveRowsOut * dstStride; j < TX_SIZE * dstStride; j += NUM_ELEMENTS)
    {
      storeCoeff(dst + j, _mm_setzero_si128());
    }
  }
}

template<X86_VEXT vext, size_t TX_SIZE, const TMatrixCoeff M[TRANSFORM_NUMBER_OF_DIRECTIONS][TX_SIZE][TX_SIZE]>
static void dct2(const TCoeff* src, TCoeff* dst, int shift, int numRowsIn, int numZeroTrailRowsIn,
                 int numZeroTrailRowsOut)
{
  static_assert(sizeof(TCoeff) == 4);
  static_assert(sizeof(TMatrixCoeff) == 2);
  CHECK(numZeroTrailRowsIn & 3, "numZeroTrailRowsIn should be a multiple of 4");
  CHECK((numRowsIn & 3) == 3, "numRowsIn mod 4 should not be 3");

  const TCoeff add = 1 << shift >> 1;

  const size_t    numActiveRowsIn  = numRowsIn - numZeroTrailRowsIn;
  const ptrdiff_t dstStride        = numRowsIn;
  const size_t    numActiveRowsOut = TX_SIZE - numZeroTrailRowsOut;

  for (size_t j = 0; j < numActiveRowsIn; j += STEP)
  {
    __m128i tmp[TX_SIZE * STEP];

    const size_t numBatchRowsIn = std::min(numActiveRowsIn - j, STEP);

    for (size_t i = 0; i < numBatchRowsIn; i++)
    {
      static_assert(N(TX_SIZE) > 1);   // minimum size of butterfly to apply

      __m128i even[N(TX_SIZE) / 2], odd[N(TX_SIZE)];

      butterfly1<TX_SIZE>(even, odd, src);
      butterfly<TX_SIZE, 4>(even, odd);
      butterfly<TX_SIZE, 8>(even, odd);
      butterfly<TX_SIZE, 16>(even, odd);
#if TU_256
      butterfly<TX_SIZE, 32>(even, odd);
      butterfly<TX_SIZE, 64>(even, odd);
#endif

      mul<TX_SIZE, N(TX_SIZE), true>(M[TRANSFORM_FORWARD], even, tmp, numActiveRowsOut, i, numBatchRowsIn);
#if TU_256
      mul<TX_SIZE, 64, false>(M[TRANSFORM_FORWARD], odd, tmp, numActiveRowsOut, i, numBatchRowsIn);
      mul<TX_SIZE, 32, false>(M[TRANSFORM_FORWARD], odd, tmp, numActiveRowsOut, i, numBatchRowsIn);
#endif
      mul<TX_SIZE, 16, false>(M[TRANSFORM_FORWARD], odd, tmp, numActiveRowsOut, i, numBatchRowsIn);
      mul<TX_SIZE, 8, false>(M[TRANSFORM_FORWARD], odd, tmp, numActiveRowsOut, i, numBatchRowsIn);
      mul<TX_SIZE, 4, false>(M[TRANSFORM_FORWARD], odd, tmp, numActiveRowsOut, i, numBatchRowsIn);
      mul<TX_SIZE, 2, false>(M[TRANSFORM_FORWARD], odd, tmp, numActiveRowsOut, i, numBatchRowsIn);

      src += TX_SIZE;
    }

    store<TX_SIZE>(tmp, dst + j, dstStride, numBatchRowsIn, add, shift, numActiveRowsOut);
  }

  clear<TX_SIZE>(numRowsIn, numActiveRowsIn, numActiveRowsOut, dst, dstStride);
}

template<X86_VEXT vext, size_t TX_SIZE>
static void matrixMultCore(const TCoeff* src, TCoeff* dst, int shift, int numRowsIn, int numZeroTrailRowsIn,
                           int numZeroTrailRowsOut, const TMatrixCoeff m[TX_SIZE][TX_SIZE])
{
  static_assert(sizeof(TCoeff) == 4);
  static_assert(sizeof(TMatrixCoeff) == 2);
  CHECK(numZeroTrailRowsIn & 3, "numZeroTrailRowsIn should be a multiple of 4");
  CHECK((numRowsIn & 3) == 3, "numRowsIn mod 4 should not be 3");

  const TCoeff add = 1 << shift >> 1;

  const size_t    numActiveRowsIn  = numRowsIn - numZeroTrailRowsIn;
  const size_t    numActiveRowsOut = TX_SIZE - numZeroTrailRowsOut;
  const ptrdiff_t dstStride        = numRowsIn;

  for (size_t j = 0; j < numActiveRowsIn; j += STEP)
  {
    const size_t numBatchRowsIn = std::min(numActiveRowsIn - j, STEP);

    __m128i tmp[TX_SIZE * STEP];

    for (size_t i = 0; i < numBatchRowsIn; i++)
    {
      mul<TX_SIZE, 1, true>(m, (__m128i*) src, tmp, numActiveRowsOut, i, numBatchRowsIn);

      src += TX_SIZE;
    }

    store<TX_SIZE>(tmp, dst + j, dstStride, numBatchRowsIn, add, shift, numActiveRowsOut);
  }

  clear<TX_SIZE>(numRowsIn, numActiveRowsIn, numActiveRowsOut, dst, dstStride);
}

template<X86_VEXT vext, size_t TX_SIZE, const TMatrixCoeff M[TRANSFORM_NUMBER_OF_DIRECTIONS][TX_SIZE][TX_SIZE]>
static void matrixMult(const TCoeff* src, TCoeff* dst, int shift, int numRowsIn, int numZeroTrailRowsIn,
                       int numZeroTrailRowsOut)
{
  matrixMultCore<vext, TX_SIZE>(src, dst, shift, numRowsIn, numZeroTrailRowsIn, numZeroTrailRowsOut,
                                M[TRANSFORM_FORWARD]);
}

}   // namespace Fwd

//---------------------------------------------------------------------------------------------------------------------

namespace Inv   // Inverse transform functions
{
template<size_t TX_SIZE, size_t FIRST, size_t D>
static inline void mul(__m128i dst[N(TX_SIZE)], const TCoeff* src, const ptrdiff_t srcStride,
                       const size_t numActiveRowsIn, const TMatrixCoeff m[TX_SIZE][TX_SIZE])
{
  constexpr size_t M = N(TX_SIZE) / D;

  if constexpr (M > 0)
  {
#if USE_AVX2
    if constexpr (M % 2 == 0)
    {
      for (size_t j = 0; j < M / 2; j++)
      {
        __m256i sum = _mm256_setzero_si256();
        for (size_t k = FIRST; k < numActiveRowsIn; k += D)
        {
          __m256i x = _mm256_set1_epi32(src[k * srcStride]);
          sum       = _mm256_add_epi32(sum, _mm256_mullo_epi32(x, loadMatrixCoeff2(&m[k][j * 2 * NUM_ELEMENTS])));
        }
        storeCoeff((TCoeff*) &dst[(FIRST == 0 ? 0 : M) + 2 * j], sum);
      }

      return;
    }
#endif
    for (size_t j = 0; j < M; j++)
    {
      __m128i sum = _mm_setzero_si128();
      for (size_t k = FIRST; k < numActiveRowsIn; k += D)
      {
        __m128i x = _mm_set1_epi32(src[k * srcStride]);
        sum       = _mm_add_epi32(sum, _mm_mullo_epi32(x, loadMatrixCoeff(&m[k][j * NUM_ELEMENTS])));
      }
      dst[(FIRST == 0 ? 0 : M) + j] = sum;
    }
  }
}

template<size_t TX_SIZE, size_t D> static inline void butterfly(__m128i even[N(TX_SIZE)], const __m128i odd[N(TX_SIZE)])
{
  constexpr size_t M = N(TX_SIZE) / D;

  if constexpr (M > 0)
  {
    // values even[0..M] and odd[M..2M] are combined into even[0..2M]
    for (size_t j = 0; j < M; j++)
    {
      const __m128i a     = even[j];
      const __m128i b     = odd[M + j];
      even[j]             = _mm_add_epi32(a, b);
      even[2 * M - j - 1] = reverse32(_mm_sub_epi32(a, b));
    }
  }
}

template<size_t TX_SIZE> static inline void store(const __m128i src[N(TX_SIZE)], TCoeff* dst, const TCoeff add,
                                                  const int shift, const TCoeff minOutVal, const TCoeff maxOutVal)
{
#if USE_AVX2
  if constexpr (N(TX_SIZE) > 1)
  {
    for (size_t j = 0; j < N(TX_SIZE) / 2; j++)
    {
      __m256i sum = _mm256_add_epi32(_mm256_loadu_si256((const __m256i*) &src[2 * j]), _mm256_set1_epi32(add));
      sum         = _mm256_sra_epi32(sum, _mm_cvtsi32_si128(shift));
      sum         = _mm256_min_epi32(sum, _mm256_set1_epi32(maxOutVal));
      sum         = _mm256_max_epi32(sum, _mm256_set1_epi32(minOutVal));

      storeCoeff(dst + 2 * NUM_ELEMENTS * j, sum);
    }

    return;
  }
#endif
  for (size_t j = 0; j < N(TX_SIZE); j++)
  {
    __m128i sum = _mm_add_epi32(src[j], _mm_set1_epi32(add));
    sum         = _mm_sra_epi32(sum, _mm_cvtsi32_si128(shift));
    sum         = _mm_min_epi32(sum, _mm_set1_epi32(maxOutVal));
    sum         = _mm_max_epi32(sum, _mm_set1_epi32(minOutVal));

    storeCoeff(dst + NUM_ELEMENTS * j, sum);
  }
}

template<size_t TX_SIZE> static inline void clear(TCoeff* dst, const size_t numActiveRowsOut, const size_t numRowsOut)
{
  for (size_t j = numActiveRowsOut * TX_SIZE; j < numRowsOut * TX_SIZE; j += NUM_ELEMENTS)
  {
    storeCoeff(dst + j, _mm_setzero_si128());
  }
}

template<X86_VEXT vext, size_t TX_SIZE, const TMatrixCoeff m[TRANSFORM_NUMBER_OF_DIRECTIONS][TX_SIZE][TX_SIZE]>
static void dct2(const TCoeff* src, TCoeff* dst, int shift, int numRowsOut, int numZeroTrailRowsOut,
                 int numZeroTrailRowsIn, const TCoeff minOutVal, const TCoeff maxOutVal)
{
  const TCoeff add = 1 << shift >> 1;

  const size_t    numActiveRowsOut = numRowsOut - numZeroTrailRowsOut;
  const size_t    numActiveRowsIn  = TX_SIZE - numZeroTrailRowsIn;
  const ptrdiff_t srcStride        = numRowsOut;
  const ptrdiff_t dstStride        = TX_SIZE;

  for (size_t i = 0; i < numActiveRowsOut; i++)
  {
    __m128i odd[N(TX_SIZE)], even[N(TX_SIZE)];

    mul<TX_SIZE, 1, 2>(odd, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);
    mul<TX_SIZE, 2, 4>(odd, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);
    mul<TX_SIZE, 4, 8>(odd, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);
    mul<TX_SIZE, 8, 16>(odd, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);
#if TU_256
    mul<TX_SIZE, 16, 32>(odd, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);
    mul<TX_SIZE, 32, 64>(odd, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);
#endif
    mul<TX_SIZE, 0, N(TX_SIZE)>(even, src, srcStride, numActiveRowsIn, m[TRANSFORM_INVERSE]);

#if TU_256
    butterfly<TX_SIZE, 64>(even, odd);
    butterfly<TX_SIZE, 32>(even, odd);
#endif
    butterfly<TX_SIZE, 16>(even, odd);
    butterfly<TX_SIZE, 8>(even, odd);
    butterfly<TX_SIZE, 4>(even, odd);
    butterfly<TX_SIZE, 2>(even, odd);

    store<TX_SIZE>(even, dst + i * dstStride, add, shift, minOutVal, maxOutVal);

    src++;
  }

  clear<TX_SIZE>(dst, numActiveRowsOut, numRowsOut);
}

template<X86_VEXT vext, size_t TX_SIZE>
static void matrixMultCore(const TCoeff* src, TCoeff* dst, const int shift, const int numRowsOut,
                           const int numZeroTrailRowsOut, const int numZeroTrailRowsIn, const TCoeff minOutVal,
                           const TCoeff maxOutVal, const TMatrixCoeff m[TX_SIZE][TX_SIZE])
{
  const TCoeff add = 1 << shift >> 1;

  const size_t    numActiveRowsOut = numRowsOut - numZeroTrailRowsOut;
  const size_t    numActiveRowsIn  = TX_SIZE - numZeroTrailRowsIn;
  const ptrdiff_t srcStride        = numRowsOut;
  const ptrdiff_t dstStride        = TX_SIZE;

  for (size_t i = 0; i < numActiveRowsOut; i++)
  {
    __m128i tmp[N(TX_SIZE)];

    mul<TX_SIZE, 0, 1>(tmp, src, srcStride, numActiveRowsIn, m);

    store<TX_SIZE>(tmp, dst + i * dstStride, add, shift, minOutVal, maxOutVal);

    src++;
  }

  clear<TX_SIZE>(dst, numActiveRowsOut, numRowsOut);
}

template<X86_VEXT vext, size_t TX_SIZE, const TMatrixCoeff M[TRANSFORM_NUMBER_OF_DIRECTIONS][TX_SIZE][TX_SIZE]>
static void matrixMult(const TCoeff* src, TCoeff* dst, int shift, int numRowsIn, int numZeroTrailRowsIn,
                       int numZeroTrailRowsOut, const TCoeff minOutVal, const TCoeff maxOutVal)
{
  matrixMultCore<vext, TX_SIZE>(src, dst, shift, numRowsIn, numZeroTrailRowsIn, numZeroTrailRowsOut, minOutVal,
                                maxOutVal, M[TRANSFORM_INVERSE]);
}
}   // namespace Inv
#endif
}   // namespace SIMD::X86::TX

//---------------------------------------------------------------------------------------------------------------------
#if INTRA_TRANS_ENC_OPT
template< X86_VEXT vext >
void forwardLfnst_SIMD(TCoeff* src, TCoeff*& dst, const int8_t*& trMat, const int trSize, const int zeroOutSize)
{
  CHECK((trSize & 0x7) || (zeroOutSize & 0x7), "trSize and zeroOutSize should be multiple of 8");

  const __m128i vrnd = _mm_set1_epi32(64);
  __m128i vmat[4], vcoef[4], vsrc;

  int trSize2 = (trSize << 1);
  int trSize3 = trSize2 + trSize;
  int trSize4 = (trSize << 2);
  for (int j = 0; j < zeroOutSize; j += 4)
  {
    TCoeff*       srcPtr = src;
    const int8_t* trMatTmp[4] = { trMat, trMat + trSize, trMat + trSize2, trMat + trSize3 };
    vcoef[0] = vcoef[1] = vcoef[2] = vcoef[3] = _mm_setzero_si128();
    for (int i = 0; i < trSize; i += 4)
    {
      vsrc = _mm_loadu_si128((const __m128i*)srcPtr);
      for (int idx = 0; idx < 4; idx++)
      {
        vmat[idx] = _mm_cvtepi8_epi32(_mm_cvtsi32_si128(*(unsigned int const*)trMatTmp[idx]));
        vcoef[idx] = _mm_add_epi32(_mm_mullo_epi32(vsrc, vmat[idx]), vcoef[idx]);
      }
      srcPtr += 4;
      trMatTmp[0] += 4; trMatTmp[1] += 4; trMatTmp[2] += 4; trMatTmp[3] += 4;
    }
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[1]);
    vcoef[2] = _mm_hadd_epi32(vcoef[2], vcoef[3]);
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[2]);
    vcoef[0] = _mm_srai_epi32(_mm_add_epi32(vcoef[0], vrnd), 7);
    _mm_storeu_si128((__m128i *)dst, vcoef[0]);

    dst += 4;
    trMat += trSize4;
  }
}

template <X86_VEXT vext>
void inverseLfnst_SIMD(TCoeff* src, TCoeff*  dst, const int8_t*  trMat, const int trSize, const int zeroOutSize, const TCoeff outputMinimum, const TCoeff outputMaximum)
{
  CHECK((trSize & 0x7) || (zeroOutSize & 0x7), "trSize and zeroOutSize should be multiple of 8");

  const __m128i vrnd = _mm_set1_epi32(64);
  __m128i vmat[4], vcoef[4], vsrc;
  __m128i vmin = _mm_set1_epi32(outputMinimum);
  __m128i vmax = _mm_set1_epi32(outputMaximum);

  int trSize2 = (trSize << 1);
  int trSize3 = trSize2 + trSize;
  int trSize4 = (trSize << 2);
  for (int j = 0; j < trSize; j += 4)
  {
    TCoeff*       srcPtr = src;
    const int8_t* trMatTmp[4] = { trMat, trMat + 1, trMat + 2, trMat + 3 };
    vcoef[0] = vcoef[1] = vcoef[2] = vcoef[3] = _mm_setzero_si128();
    for (int i = 0; i < zeroOutSize; i += 4)
    {
      vsrc = _mm_loadu_si128((const __m128i*)srcPtr);
      for (int idx = 0; idx < 4; idx++)
      {
        vmat[idx] = _mm_set_epi32(*(trMatTmp[idx] + trSize3), *(trMatTmp[idx] + trSize2), *(trMatTmp[idx] + trSize), *trMatTmp[idx]);
        vcoef[idx] = _mm_add_epi32(_mm_mullo_epi32(vsrc, vmat[idx]), vcoef[idx]);
      }
      srcPtr += 4;
      trMatTmp[0] += trSize4; trMatTmp[1] += trSize4; trMatTmp[2] += trSize4; trMatTmp[3] += trSize4;
    }
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[1]);
    vcoef[2] = _mm_hadd_epi32(vcoef[2], vcoef[3]);
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[2]);
    vcoef[0] = _mm_srai_epi32(_mm_add_epi32(vcoef[0], vrnd), 7);
    vcoef[0] = _mm_min_epi32(vmax, _mm_max_epi32(vmin, vcoef[0]));
    _mm_storeu_si128((__m128i *)dst, vcoef[0]);

    dst += 4;
    trMat += 4;
  }
}
#endif
#if JVET_AC0130_NSPT && INTRA_TRANS_ENC_OPT
template< X86_VEXT vext >
void computeFwdNspt_SIMD(TCoeff* src, TCoeff* dst, const uint32_t mode, const uint32_t width, const uint32_t height, const int shift_1st, const int shift_2nd, int zeroOutSize, int nsptIdx
#if NSPT_GROUPS
  , int grpIdx
#endif
)
{
  int trSize = width * height;

#if NSPT_GROUPS
  const int8_t* trMat = TrQuant::getNsptMatrix(mode, width, height, nsptIdx, grpIdx);
#else
  const int8_t* trMat = TrQuant::getNsptMatrix(mode, width, height, nsptIdx);
#endif

  int shift = shift_1st + shift_2nd - 7;
  int rnd = 1 << (shift - 1);

  const __m128i vrnd = _mm_set1_epi32(rnd);
  __m128i vmat[4], vcoef[4], vsrc;

  int trSize2 = (trSize << 1);
  int trSize3 = trSize2 + trSize;
  int trSize4 = (trSize << 2);
  for (int j = 0; j < zeroOutSize; j += 4)
  {
    TCoeff*       srcPtr = src;

    const int8_t* trMatTmp[4] = { trMat, trMat + trSize, trMat + trSize2, trMat + trSize3 };
    vcoef[0] = vcoef[1] = vcoef[2] = vcoef[3] = _mm_setzero_si128();
    for (int i = 0; i < trSize; i += 4)
    {
      vsrc = _mm_loadu_si128((const __m128i*)srcPtr);
      for (int idx = 0; idx < 4; idx++)
      {
        vmat[idx] = _mm_cvtepi8_epi32(_mm_cvtsi32_si128(*(unsigned int const*)trMatTmp[idx]));
        vcoef[idx] = _mm_add_epi32(_mm_mullo_epi32(vsrc, vmat[idx]), vcoef[idx]);
      }
      srcPtr += 4;
      trMatTmp[0] += 4; trMatTmp[1] += 4; trMatTmp[2] += 4; trMatTmp[3] += 4;
    }
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[1]);
    vcoef[2] = _mm_hadd_epi32(vcoef[2], vcoef[3]);
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[2]);
    vcoef[0] = _mm_srai_epi32(_mm_add_epi32(vcoef[0], vrnd), shift);
    _mm_storeu_si128((__m128i *)dst, vcoef[0]);

    dst += 4;
    trMat += trSize4;
  }
}

template <X86_VEXT vext>
void computeInvNspt_SIMD(TCoeff* src, TCoeff* dst, const uint32_t mode, const uint32_t width, const uint32_t height, const int shift_1st, const int shift_2nd,
  const int maxLog2TrDynamicRange, int zeroOutSize, int nsptIdx
#if NSPT_GROUPS
  , int grpIdx
#endif
)
{
  int trSize = width * height;

  const TCoeff    outputMinimum = -(1 << maxLog2TrDynamicRange);
  const TCoeff    outputMaximum = (1 << maxLog2TrDynamicRange) - 1;

#if NSPT_GROUPS
  const int8_t* trMat = TrQuant::getNsptMatrix(mode, width, height, nsptIdx, grpIdx);
#else
  const int8_t* trMat = TrQuant::getNsptMatrix(mode, width, height, nsptIdx);
#endif

  int shift = shift_1st + shift_2nd - 7;
  int rnd = 1 << (shift - 1);

  const __m128i vrnd = _mm_set1_epi32(rnd);
  __m128i vmat[4], vcoef[4], vsrc;
  __m128i vmin = _mm_set1_epi32(outputMinimum);
  __m128i vmax = _mm_set1_epi32(outputMaximum);

  int trSize2 = (trSize << 1);
  int trSize3 = trSize2 + trSize;
  int trSize4 = (trSize << 2);
  for (int j = 0; j < trSize; j += 4)
  {
    TCoeff*       srcPtr = src;

    const int8_t* trMatTmp[4] = { trMat, trMat + 1, trMat + 2, trMat + 3 };
    vcoef[0] = vcoef[1] = vcoef[2] = vcoef[3] = _mm_setzero_si128();
    for (int i = 0; i < zeroOutSize; i += 4)
    {
      vsrc = _mm_loadu_si128((const __m128i*)srcPtr);
      for (int idx = 0; idx < 4; idx++)
      {
        vmat[idx] = _mm_set_epi32(*(trMatTmp[idx] + trSize3), *(trMatTmp[idx] + trSize2), *(trMatTmp[idx] + trSize), *trMatTmp[idx]);
        vcoef[idx] = _mm_add_epi32(_mm_mullo_epi32(vsrc, vmat[idx]), vcoef[idx]);
      }
      srcPtr += 4;
      trMatTmp[0] += trSize4; trMatTmp[1] += trSize4; trMatTmp[2] += trSize4; trMatTmp[3] += trSize4;
    }
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[1]);
    vcoef[2] = _mm_hadd_epi32(vcoef[2], vcoef[3]);
    vcoef[0] = _mm_hadd_epi32(vcoef[0], vcoef[2]);
    vcoef[0] = _mm_srai_epi32(_mm_add_epi32(vcoef[0], vrnd), shift);
    vcoef[0] = _mm_min_epi32(vmax, _mm_max_epi32(vmin, vcoef[0]));
    _mm_storeu_si128((__m128i *)dst, vcoef[0]);

    dst += 4;
    trMat += 4;
  }
}
#endif
//---------------------------------------------------------------------------------------------------------------------
template<X86_VEXT vext> void TrQuant::_initX86()
{
#if RExt__HIGH_BIT_DEPTH_SUPPORT
  // No HBD implementation so far
#else
  m_fwdTx[TransType::DCT2][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreDCT2P4>;
  m_fwdTx[TransType::DCT2][2] = SIMD::X86::TX::Fwd::dct2<vext, 8, g_trCoreDCT2P8>;
  m_fwdTx[TransType::DCT2][3] = SIMD::X86::TX::Fwd::dct2<vext, 16, g_trCoreDCT2P16>;
  m_fwdTx[TransType::DCT2][4] = SIMD::X86::TX::Fwd::dct2<vext, 32, g_trCoreDCT2P32>;
  m_fwdTx[TransType::DCT2][5] = SIMD::X86::TX::Fwd::dct2<vext, 64, g_trCoreDCT2P64>;
#if TU_256
  m_fwdTx[TransType::DCT2][6] = SIMD::X86::TX::Fwd::dct2<vext, 128, g_trCoreDCT2P128>;
  m_fwdTx[TransType::DCT2][7] = SIMD::X86::TX::Fwd::dct2<vext, 256, g_trCoreDCT2P256>;
#endif

  m_fwdTx[TransType::DST7][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreDST7P4>;
  m_fwdTx[TransType::DST7][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trCoreDST7P8>;
  m_fwdTx[TransType::DST7][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trCoreDST7P16>;
  m_fwdTx[TransType::DST7][4] = SIMD::X86::TX::Fwd::matrixMult<vext, 32, g_trCoreDST7P32>;
#if TU_256
  m_fwdTx[TransType::DST7][5] = SIMD::X86::TX::Fwd::matrixMult<vext, 64,  g_trCoreDST7P64>;
  m_fwdTx[TransType::DST7][6] = SIMD::X86::TX::Fwd::matrixMult<vext, 128, g_trCoreDST7P128>;
  m_fwdTx[TransType::DST7][7] = SIMD::X86::TX::Fwd::matrixMult<vext, 256, g_trCoreDST7P256>;
#endif

  m_fwdTx[TransType::DCT8][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreDCT8P4>;
  m_fwdTx[TransType::DCT8][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trCoreDCT8P8>;
  m_fwdTx[TransType::DCT8][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trCoreDCT8P16>;
  m_fwdTx[TransType::DCT8][4] = SIMD::X86::TX::Fwd::matrixMult<vext, 32, g_trCoreDCT8P32>;
#if TU_256
  m_fwdTx[TransType::DCT8][5] = SIMD::X86::TX::Fwd::matrixMult<vext, 64,  g_trCoreDCT8P64>;
  m_fwdTx[TransType::DCT8][6] = SIMD::X86::TX::Fwd::matrixMult<vext, 128, g_trCoreDCT8P128>;
  m_fwdTx[TransType::DCT8][7] = SIMD::X86::TX::Fwd::matrixMult<vext, 256, g_trCoreDCT8P256>;
#endif

  m_invTx[TransType::DCT2][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreDCT2P4>;
  m_invTx[TransType::DCT2][2] = SIMD::X86::TX::Inv::dct2<vext, 8, g_trCoreDCT2P8>;
  m_invTx[TransType::DCT2][3] = SIMD::X86::TX::Inv::dct2<vext, 16, g_trCoreDCT2P16>;
  m_invTx[TransType::DCT2][4] = SIMD::X86::TX::Inv::dct2<vext, 32, g_trCoreDCT2P32>;
  m_invTx[TransType::DCT2][5] = SIMD::X86::TX::Inv::dct2<vext, 64, g_trCoreDCT2P64>;
#if TU_256
  m_invTx[TransType::DCT2][6] = SIMD::X86::TX::Inv::dct2<vext, 128, g_trCoreDCT2P128>;
  m_invTx[TransType::DCT2][7] = SIMD::X86::TX::Inv::dct2<vext, 256, g_trCoreDCT2P256>;
#endif

  m_invTx[TransType::DST7][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreDST7P4>;
  m_invTx[TransType::DST7][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trCoreDST7P8>;
  m_invTx[TransType::DST7][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trCoreDST7P16>;
  m_invTx[TransType::DST7][4] = SIMD::X86::TX::Inv::matrixMult<vext, 32, g_trCoreDST7P32>;
#if TU_256
  m_invTx[TransType::DST7][5] = SIMD::X86::TX::Inv::matrixMult<vext, 64, g_trCoreDST7P64>;
  m_invTx[TransType::DST7][6] = SIMD::X86::TX::Inv::matrixMult<vext, 128, g_trCoreDST7P128>;
  m_invTx[TransType::DST7][7] = SIMD::X86::TX::Inv::matrixMult<vext, 256, g_trCoreDST7P256>;
#endif

  m_invTx[TransType::DCT8][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreDCT8P4>;
  m_invTx[TransType::DCT8][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trCoreDCT8P8>;
  m_invTx[TransType::DCT8][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trCoreDCT8P16>;
  m_invTx[TransType::DCT8][4] = SIMD::X86::TX::Inv::matrixMult<vext, 32, g_trCoreDCT8P32>;
#if TU_256
  m_invTx[TransType::DCT8][5] = SIMD::X86::TX::Inv::matrixMult<vext, 64,  g_trCoreDCT8P64>;
  m_invTx[TransType::DCT8][6] = SIMD::X86::TX::Inv::matrixMult<vext, 128, g_trCoreDCT8P128>;
  m_invTx[TransType::DCT8][7] = SIMD::X86::TX::Inv::matrixMult<vext, 256, g_trCoreDCT8P256>;
#endif

#if JVET_W0103_INTRA_MTS
  m_fwdTx[TransType::DCT5][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreDCT5P4>;
  m_fwdTx[TransType::DCT5][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trCoreDCT5P8>;
  m_fwdTx[TransType::DCT5][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trCoreDCT5P16>;
  m_fwdTx[TransType::DCT5][4] = SIMD::X86::TX::Fwd::matrixMult<vext, 32, g_trCoreDCT5P32>;
  m_fwdTx[TransType::DCT5][5] = SIMD::X86::TX::Fwd::matrixMult<vext, 64, g_trCoreDCT5P64>;
  m_fwdTx[TransType::DCT5][6] = SIMD::X86::TX::Fwd::matrixMult<vext, 128, g_trCoreDCT5P128>;
  m_fwdTx[TransType::DCT5][7] = SIMD::X86::TX::Fwd::matrixMult<vext, 256, g_trCoreDCT5P256>;

  m_invTx[TransType::DCT5][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreDCT5P4>;
  m_invTx[TransType::DCT5][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trCoreDCT5P8>;
  m_invTx[TransType::DCT5][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trCoreDCT5P16>;
  m_invTx[TransType::DCT5][4] = SIMD::X86::TX::Inv::matrixMult<vext, 32, g_trCoreDCT5P32>;
  m_invTx[TransType::DCT5][5] = SIMD::X86::TX::Inv::matrixMult<vext, 64, g_trCoreDCT5P64>;
  m_invTx[TransType::DCT5][6] = SIMD::X86::TX::Inv::matrixMult<vext, 128, g_trCoreDCT5P128>;
  m_invTx[TransType::DCT5][7] = SIMD::X86::TX::Inv::matrixMult<vext, 256, g_trCoreDCT5P256>;

  m_fwdTx[TransType::DST4][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreDST4P4>;
  m_fwdTx[TransType::DST4][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trCoreDST4P8>;
  m_fwdTx[TransType::DST4][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trCoreDST4P16>;
  m_fwdTx[TransType::DST4][4] = SIMD::X86::TX::Fwd::matrixMult<vext, 32, g_trCoreDST4P32>;
  m_fwdTx[TransType::DST4][5] = SIMD::X86::TX::Fwd::matrixMult<vext, 64, g_trCoreDST4P64>;
  m_fwdTx[TransType::DST4][6] = SIMD::X86::TX::Fwd::matrixMult<vext, 128, g_trCoreDST4P128>;
  m_fwdTx[TransType::DST4][7] = SIMD::X86::TX::Fwd::matrixMult<vext, 256, g_trCoreDST4P256>;
      
  m_invTx[TransType::DST4][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreDST4P4>;
  m_invTx[TransType::DST4][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trCoreDST4P8>;
  m_invTx[TransType::DST4][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trCoreDST4P16>;
  m_invTx[TransType::DST4][4] = SIMD::X86::TX::Inv::matrixMult<vext, 32, g_trCoreDST4P32>;
  m_invTx[TransType::DST4][5] = SIMD::X86::TX::Inv::matrixMult<vext, 64, g_trCoreDST4P64>;
  m_invTx[TransType::DST4][6] = SIMD::X86::TX::Inv::matrixMult<vext, 128, g_trCoreDST4P128>;
  m_invTx[TransType::DST4][7] = SIMD::X86::TX::Inv::matrixMult<vext, 256, g_trCoreDST4P256>;

  m_fwdTx[TransType::DST1][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreDST1P4>;
  m_fwdTx[TransType::DST1][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trCoreDST1P8>;
  m_fwdTx[TransType::DST1][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trCoreDST1P16>;
  m_fwdTx[TransType::DST1][4] = SIMD::X86::TX::Fwd::matrixMult<vext, 32, g_trCoreDST1P32>;
  m_fwdTx[TransType::DST1][5] = SIMD::X86::TX::Fwd::matrixMult<vext, 64, g_trCoreDST1P64>;
  m_fwdTx[TransType::DST1][6] = SIMD::X86::TX::Fwd::matrixMult<vext, 128, g_trCoreDST1P128>;
  m_fwdTx[TransType::DST1][7] = SIMD::X86::TX::Fwd::matrixMult<vext, 256, g_trCoreDST1P256>;
       
  m_invTx[TransType::DST1][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreDST1P4>;
  m_invTx[TransType::DST1][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trCoreDST1P8>;
  m_invTx[TransType::DST1][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trCoreDST1P16>;
  m_invTx[TransType::DST1][4] = SIMD::X86::TX::Inv::matrixMult<vext, 32, g_trCoreDST1P32>;
  m_invTx[TransType::DST1][5] = SIMD::X86::TX::Inv::matrixMult<vext, 64, g_trCoreDST1P64>;
  m_invTx[TransType::DST1][6] = SIMD::X86::TX::Inv::matrixMult<vext, 128, g_trCoreDST1P128>;
  m_invTx[TransType::DST1][7] = SIMD::X86::TX::Inv::matrixMult<vext, 256, g_trCoreDST1P256>;

  m_fwdTx[TransType::IDTR][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trCoreIDTRP4>;
  m_fwdTx[TransType::IDTR][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trCoreIDTRP8>;
  m_fwdTx[TransType::IDTR][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trCoreIDTRP16>;
  m_fwdTx[TransType::IDTR][4] = SIMD::X86::TX::Fwd::matrixMult<vext, 32, g_trCoreIDTRP32>;
  m_fwdTx[TransType::IDTR][5] = SIMD::X86::TX::Fwd::matrixMult<vext, 64, g_trCoreIDTRP64>;
  m_fwdTx[TransType::IDTR][6] = SIMD::X86::TX::Fwd::matrixMult<vext, 128, g_trCoreIDTRP128>;
  m_fwdTx[TransType::IDTR][7] = SIMD::X86::TX::Fwd::matrixMult<vext, 256, g_trCoreIDTRP256>;

  m_invTx[TransType::IDTR][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trCoreIDTRP4>;
  m_invTx[TransType::IDTR][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trCoreIDTRP8>;
  m_invTx[TransType::IDTR][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trCoreIDTRP16>;
  m_invTx[TransType::IDTR][4] = SIMD::X86::TX::Inv::matrixMult<vext, 32, g_trCoreIDTRP32>;
  m_invTx[TransType::IDTR][5] = SIMD::X86::TX::Inv::matrixMult<vext, 64, g_trCoreIDTRP64>;
  m_invTx[TransType::IDTR][6] = SIMD::X86::TX::Inv::matrixMult<vext, 128, g_trCoreIDTRP128>;
  m_invTx[TransType::IDTR][7] = SIMD::X86::TX::Inv::matrixMult<vext, 256, g_trCoreIDTRP256>;
#endif
#if JVET_AA0133_INTER_MTS_OPT
  m_fwdTx[TransType::KLT0][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trInterKLT0P4>;
  m_fwdTx[TransType::KLT0][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trInterKLT0P8>;
  m_fwdTx[TransType::KLT0][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trInterKLT0P16>;

  m_invTx[TransType::KLT0][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trInterKLT0P4>;
  m_invTx[TransType::KLT0][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trInterKLT0P8>;
  m_invTx[TransType::KLT0][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trInterKLT0P16>;

  m_fwdTx[TransType::KLT1][1] = SIMD::X86::TX::Fwd::matrixMult<vext, 4, g_trInterKLT1P4>;
  m_fwdTx[TransType::KLT1][2] = SIMD::X86::TX::Fwd::matrixMult<vext, 8, g_trInterKLT1P8>;
  m_fwdTx[TransType::KLT1][3] = SIMD::X86::TX::Fwd::matrixMult<vext, 16, g_trInterKLT1P16>;

  m_invTx[TransType::KLT1][1] = SIMD::X86::TX::Inv::matrixMult<vext, 4, g_trInterKLT1P4>;
  m_invTx[TransType::KLT1][2] = SIMD::X86::TX::Inv::matrixMult<vext, 8, g_trInterKLT1P8>;
  m_invTx[TransType::KLT1][3] = SIMD::X86::TX::Inv::matrixMult<vext, 16, g_trInterKLT1P16>;
#endif
#endif
#if INTRA_TRANS_ENC_OPT 
  m_fwdLfnst = forwardLfnst_SIMD<vext>;
  m_invLfnst = inverseLfnst_SIMD<vext>;
#endif
#if JVET_AC0130_NSPT && INTRA_TRANS_ENC_OPT
  m_computeFwdNspt = computeFwdNspt_SIMD<vext>;
  m_computeInvNspt = computeInvNspt_SIMD<vext>;
#endif
}

template void TrQuant::_initX86<SIMDX86>();
#endif
