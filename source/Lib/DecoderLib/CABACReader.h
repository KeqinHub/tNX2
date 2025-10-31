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

/** \file     CABACReader.h
 *  \brief    Reader for low level syntax
 */

#ifndef __CABACREADER__
#define __CABACREADER__

#include "BinDecoder.h"

#include "CommonLib/ContextModelling.h"
#include "CommonLib/MotionInfo.h"
#include "CommonLib/UnitPartitioner.h"


class CABACReader
{
public:
#if JVET_Z0135_TEMP_CABAC
  CABACReader(BinDecoderBase& binDecoder, CABACDataStore* cabacDataStore) : m_binDecoder(binDecoder), m_bitstream(nullptr)
  {
    m_CABACDataStore = cabacDataStore;
  }
#else
  CABACReader(BinDecoderBase& binDecoder) : m_binDecoder(binDecoder), m_bitstream(nullptr) {}
#endif

  virtual ~CABACReader() {}

public:
  void        initCtxModels             ( Slice&                        slice );
  void        initBitstream(InputBitstream *bitstream)
  {
    m_bitstream = bitstream;
    m_binDecoder.init(m_bitstream);
  }
  const Ctx &getCtx() const { return m_binDecoder.getCtx(); }
  Ctx       &getCtx() { return m_binDecoder.getCtx(); }
#if JVET_AG0117_CABAC_SPATIAL_TUNING
  void                  setBinBufferActive(bool b) { m_binDecoder.setBinBufferActive(b); }
  void                  setBinBuffer(BinStoreVector *bb) { m_binDecoder.setBinBuffer(bb); }
  const BinStoreVector *getBinBuffer()             const { return m_binDecoder.getBinBuffer(); }
  void                  updateCtxs(BinStoreVector *bb) { m_binDecoder.updateCtxs(bb); }
#endif
#if JVET_AI0087_BTCUS_RESTRICTION
  bool         isLumaNonBoundaryCu(const Partitioner& partitioner, SizeType picWidth, SizeType picHeight);
  void         setBtFirstPart(const Partitioner& partitioner, SizeType blockSize, CodingStructure& cs, PartSplit setValue);
#endif

public:
  // slice segment data (clause 7.3.8.1)
  bool        terminating_bit           ();
  void        remaining_bytes           ( bool                          noTrailingBytesExpected );

  // coding tree unit (clause 7.3.8.2)
  void coding_tree_unit(CodingStructure &cs, const UnitArea &area, EnumArray<int, ChannelType> &qps,
                        unsigned ctuRsAddr);
#if NN_LF_UNIFIED
  void readNnlfUnifiedParameters(CodingStructure& cs);
#endif
  // sao (clause 7.3.8.3)
  void        sao                       ( CodingStructure&              cs,     unsigned        ctuRsAddr );

#if JVET_V0094_AF0112_BILATERAL_FILTER
  void        bif                      ( const ComponentID compID, CodingStructure&              cs);
  void        bif                      ( const ComponentID compID, CodingStructure&              cs, unsigned ctuRsAddr);
#endif

#if CCSAO
  void        ccSaoControlIdc           ( CodingStructure &cs, const ComponentID compID, const int curIdx, uint8_t *controlIdc, Position lumaPos, int setNum );
#endif
  void        readAlfCtuFilterIndex(CodingStructure&              cs, unsigned        ctuRsAddr);

  void ccAlfFilterControlIdc(CodingStructure &cs, const ComponentID compID, const int curIdx, uint8_t *filterControlIdc,
                             Position lumaPos, int filterCount);

#if JVET_AK0065_TALF
  void readTAlfFilterControlIdc(CodingStructure& cs, const ComponentID compID, const int curIdx, TAlfCtbParam* filterControlIdc, Position lumaPos);
#endif
#if JVET_AL0153_ALF_CCCM
  void        lfCccm(CodingStructure& cs, const uint32_t ctuRsAddr);
#endif

  // coding (quad)tree (clause 7.3.8.4)
  void        coding_tree               ( CodingStructure&              cs,     Partitioner&    pm,       CUCtx& cuCtx, Partitioner* pPartitionerChroma = nullptr, CUCtx* pCuCtxChroma = nullptr);
  PartSplit   split_cu_mode             ( CodingStructure&              cs,     Partitioner&    pm );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  ModeType    mode_constraint           ( CodingStructure&              cs,     Partitioner&    pm,       const PartSplit splitMode );
#endif

  // coding unit (clause 7.3.8.5)
  void        coding_unit               ( CodingUnit&                   cu,     Partitioner&    pm,       CUCtx& cuCtx );
  void        cu_skip_flag              ( CodingUnit&                   cu );
  void        pred_mode                 ( CodingUnit&                   cu );
  void        bdpcm_mode                ( CodingUnit&                   cu,     const ComponentID compID );
#if ENABLE_OBMC
  void        obmc_flag                 ( CodingUnit&                   cu );
#endif
  void        cu_pred_data              ( CodingUnit&                   cu );
  void        cu_bcw_flag               ( CodingUnit&                   cu );
  void        extend_ref_line           (CodingUnit&                     cu);
#if TMRL
  void        cuTmrlFlag                ( CodingUnit&                   cu );
#if TMRL_CHROMA
  void        intraChromaTmrl           ( PredictionUnit&               pu );
#endif
#endif
  void        intra_luma_pred_modes     ( CodingUnit&                   cu );
#if TIMD
  void        cu_timd_flag              ( CodingUnit&                   cu );
  void        cu_timd_merge_flag        ( CodingUnit&                   cu );
#endif
#if SGPM
  void        sgpm_flag                 (CodingUnit&                    cu );
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  void cu_pnn_flag(CodingUnit& cu);
#endif
  void        intra_chroma_pred_modes   ( CodingUnit&                   cu );
  bool        intra_chroma_lmc_mode     ( PredictionUnit&               pu );
  void        intra_chroma_pred_mode    ( PredictionUnit&               pu );
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void        decoderDerivedCcpModes    ( PredictionUnit&               pu );
#endif
#if INTRA_CHROMA_CCCM
  void        cccmFlag                  ( PredictionUnit&               pu );
#endif

#if JVET_AD0120_LBCCP
  void        lbccpFlag(PredictionUnit &pu);
#endif
#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void        intraCcpMergeIndex          ( PredictionUnit&               pu );
#endif
#if JVET_Z0050_CCLM_SLOPE
  void        cclmDelta                 (PredictionUnit&               pu,    int8_t  &delta);
  void        cclmDeltaSlope            (PredictionUnit&               pu);
#endif
#if JVET_AA0126_GLM
  void        glmIdc                    ( PredictionUnit&               pu );
#endif
  void        cu_residual               ( CodingUnit&                   cu,     Partitioner&    pm,       CUCtx& cuCtx );
  void        rqt_root_cbf              ( CodingUnit&                   cu );
  void        adaptive_color_transform(CodingUnit&             cu);
  void        sbt_mode                  ( CodingUnit&                   cu );
  void        end_of_ctu                ( CodingUnit&                   cu,     CUCtx&          cuCtx );
#if INTRA_TMP
  void        tmp_flag                  ( CodingUnit&                   cu );
#endif
  void        mip_flag                  ( CodingUnit&                   cu );
  void        mip_pred_modes            ( CodingUnit&                   cu );
  void        mip_pred_mode             ( PredictionUnit&               pu );
#if DIMD
  void        dimd_flag                 ( CodingUnit&                   cu );
  void        obic_flag                 ( CodingUnit&                   cu );
#endif
#if JVET_AK0059_MDIP
  void        mdip_flag                 ( CodingUnit&                   cu );
#endif
  void        cu_palette_info           ( CodingUnit&                   cu,     ComponentID     compBegin, uint32_t numComp, CUCtx& cuCtx );
  void        cuPaletteSubblockInfo(CodingUnit& cu, ComponentID compBegin, uint32_t numComp, int subSetId,
                                    uint32_t& prevRunPos, PLTRunMode& prevRunType);
#if EIP
  void        cu_eip_flag               ( CodingUnit& cu                   );
#endif
  // prediction unit (clause 7.3.8.6)
  void        prediction_unit           ( PredictionUnit&               pu );
#if JVET_AC0104_IBC_BVD_PREDICTION
  void        mvsd_data                 ( PredictionUnit&               pu );
#endif
  void        merge_flag                ( PredictionUnit&               pu );
  void        merge_data                ( PredictionUnit&               pu );
  void        affine_flag               ( CodingUnit&                   cu );
  void        subblock_merge_flag       ( CodingUnit&                   cu );
  void        merge_idx                 ( PredictionUnit&               pu );
  void        mmvd_merge_idx(PredictionUnit&               pu);
#if AFFINE_MMVD
  void        affine_mmvd_data          ( PredictionUnit&               pu );
#endif
#if JVET_AA0061_IBC_MBVD
  void        ibcMbvdData               ( PredictionUnit&               pu );
#endif
  void        imv_mode                  ( CodingUnit&                   cu );
  void        affine_amvr_mode          ( CodingUnit&                   cu );
  void        inter_pred_idc            ( PredictionUnit&               pu );
  void        ref_idx                   ( PredictionUnit&               pu,     RefPicList      eRefList );
  void        mvp_flag                  ( PredictionUnit&               pu,     RefPicList      eRefList );
  void        ciip_flag(PredictionUnit &pu
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
                      , bool parseFlag = true
#endif
  );
#if JVET_AG0135_AFFINE_CIIP
  void        ciipAffineFlag         ( PredictionUnit&               pu );
#endif
  void        smvd_mode              ( PredictionUnit&               pu );
#if AMVP_MERGE_MODE
  void        amvpMerge_mode(PredictionUnit&               pu);
#endif
#if ADAPT_DMVR
  void        bm_merge_flag(PredictionUnit&               pu);
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  void        affBmFlag                ( PredictionUnit&               pu);
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
  void        amvpSbTmvpFlag           ( PredictionUnit&               pu);
  void        amvpSbTmvpMvdCoding      ( PredictionUnit&               pu, Mv& rMvd);
#endif
#if GPM_BASE_CHANGE
  int        geo_merge_idx_1part       (PredictionUnit&                 pu,     const int maxCand
#if GPM_EXTENSION
                                        , bool isAffine = false
#endif
  );
#endif
#if GPM_EXTENSION
  void        geo_mmvd_idx             ( PredictionUnit& pu, uint8_t partIdx );
  void        geoAdaptiveBlendingIdx   ( PredictionUnit& pu );
#endif
#if MULTI_HYP_PRED
  int         ref_idx_mh(const int                     numRef);
  void        mh_pred_data(PredictionUnit&               pu);
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  void        ibcBiPredictionFlag       ( PredictionUnit&               pu );
  void        ibcMergeIdx1              ( PredictionUnit&               pu );
#endif
#if JVET_AC0112_IBC_CIIP
  void        ibcCiipFlag               ( PredictionUnit&               pu );
  void        ibcCiipIntraIdx           ( PredictionUnit&               pu );
#endif
#if JVET_AC0112_IBC_GPM
  void        ibcGpmFlag                ( PredictionUnit&               pu );
  void        ibcGpmMergeIdx            ( PredictionUnit&               pu );
  void        ibcGpmAdaptBlendIdx       ( PredictionUnit&               pu );
#endif
#if JVET_AC0112_IBC_LIC
  void        ibcLicFlag                ( CodingUnit&                   cu );
#endif

  // transform tree (clause 7.3.8.8)
  void        transform_tree            ( CodingStructure&              cs, Partitioner&    pm, CUCtx& cuCtx, const PartSplit ispType = TU_NO_ISP, const int subTuIdx = -1 
#if JVET_AE0102_LFNST_CTX  
    , const bool codeTuCoeff = false
#endif 
  );
  bool cbf_comp(const CompArea &area, unsigned depth, bool prevCbf, BdpcmMode bdpcmMode);

  // mvd coding (clause 7.3.8.9)
  void        mvd_coding                ( Mv &rMvd 
#if JVET_AA0070_RRIBC
                                        , const int rribc_flip_type = 0
#endif
  );

#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AC0104_IBC_BVD_PREDICTION
  // bvd coding
  void        bvdCoding                 ( Mv &rMvd
#if JVET_AC0104_IBC_BVD_PREDICTION
                                        , MvdSuffixInfo &si, const bool useBvdPred = true
#endif
#if JVET_AA0070_RRIBC
                                        , const int rribcFlipType = 0
#endif
                                         );
  unsigned    xReadBvdContext           ( unsigned ctxT, int offset, int param );
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
  unsigned    xReadBvdContextPrefix     ( unsigned ctxT, int offset, int param );
  unsigned    xReadBvdContextSuffix     ( int symbol, int param );
  void        bvdCodingRemainder        ( Mv& rMvd, MvdSuffixInfo& si, const int imv );
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
  void        mvsdIdxFunc               ( PredictionUnit &pu, RefPicList eRefList );
#endif

  // transform unit (clause 7.3.8.10)
  void        transform_unit            ( TransformUnit&                tu,     CUCtx&          cuCtx, Partitioner& pm,        const int subTuCounter = -1 
#if JVET_AE0102_LFNST_CTX  
    , const bool codeTuCoeff = false
#endif  
  );
  void        cu_qp_delta               ( CodingUnit&                   cu,     int             predQP, int8_t& qp );
  void        cu_chroma_qp_offset       ( CodingUnit&                   cu );

  // residual coding (clause 7.3.8.11)
  void        residual_coding           ( TransformUnit&                tu,     ComponentID     compID, CUCtx& cuCtx 
#if JVET_AE0102_LFNST_CTX  
    , const bool codeTuCoeff = true
#endif     
  );
  void        ts_flag                   ( TransformUnit&                tu,     ComponentID     compID );
  void        mts_idx                   ( CodingUnit&                   cu,     CUCtx&          cuCtx  );
  void        residual_lfnst_mode       ( CodingUnit&                   cu,     CUCtx&          cuCtx  );
  void        isp_mode                  ( CodingUnit&                   cu );
  int         last_sig_coeff            ( CoeffCodingContext&           cctx,   TransformUnit& tu, ComponentID   compID );
  void        residual_coding_subblock  ( CoeffCodingContext&           cctx,   TCoeff*         coeff
#if SIGN_PREDICTION
                                , SignType* sign
#endif
#if TCQ_8STATES
                                , const uint64_t stateTransTable
#else
                                , const int stateTransTable
#endif
                                , int& state
#if JVET_AE0102_LFNST_CTX
                                , int lfnstIdx
#endif
  );
  void        residual_codingTS         ( TransformUnit&                tu,     ComponentID     compID );
  void        residual_coding_subblockTS( CoeffCodingContext&           cctx,   TCoeff*         coeff, int riceParam);
  void        joint_cb_cr               ( TransformUnit&                tu,     const int cbfMask );
#if SIGN_PREDICTION
  void        parsePredictedSigns       ( TransformUnit &tu, ComponentID compID );
#endif


private:
  unsigned    unary_max_symbol          ( unsigned ctxId0, unsigned ctxIdN, unsigned maxSymbol );
  unsigned    unary_max_eqprob          (                                   unsigned maxSymbol );
  unsigned    exp_golomb_eqprob         ( unsigned count );
  unsigned    get_num_bits_read() { return m_binDecoder.getNumBitsRead(); }

  void        xReadTruncBinCode(uint32_t &symbol, uint32_t numSymbols);
  void        parseScanRotationModeFlag ( CodingUnit& cu,           ComponentID compBegin );
  void        xDecodePLTPredIndicator   ( CodingUnit& cu,           uint32_t maxPLTSize,   ComponentID compBegin );
  void        xAdjustPLTIndex           ( CodingUnit& cu,           Pel curLevel,          uint32_t idx, PelBuf& paletteIdx, PLTtypeBuf& paletteRunType, int maxSymbol, ComponentID compBegin );
#if INTER_LIC
  void        cu_lic_flag               ( CodingUnit& cu );
#endif
#if INTER_CCCM
  void        interCccm(TransformUnit& tu);
#endif
public:
#if JVET_AA0070_RRIBC
  void        rribc_data                ( CodingUnit &cu );
#endif
#if JVET_Z0135_TEMP_CABAC
  CABACDataStore* m_CABACDataStore;
#endif
private:
  BinDecoderBase &m_binDecoder;
  InputBitstream *m_bitstream;
  ScanElement*    m_scanOrder;
};


class CABACDecoder
{
public:
#if JVET_Z0135_TEMP_CABAC
  CABACDecoder()
    : m_CABACReaderStd(m_BinDecoderStd, nullptr)
    , m_CABACReader{ &m_CABACReaderStd }
    , m_CABACDataStore(nullptr)
  {
    m_CABACDataStore = new CABACDataStore;

    m_CABACReaderStd.m_CABACDataStore = m_CABACDataStore;

#if JVET_AG0117_CABAC_SPATIAL_TUNING
    m_BinDecoderStd.initBufferer(CABAC_SPATIAL_MAX_BINS, Ctx::NumberOfContexts, CABAC_SPATIAL_MAX_BINS_PER_CTX);
#endif

    for (int i = 0; i < to_underlying(BpmType::NUM) - 1; i++)
    {
      m_CABACReader[BpmType(i)]->m_CABACDataStore = m_CABACDataStore;
    }
  }

  virtual ~CABACDecoder()
  {
    if (m_CABACDataStore)
    {
      delete m_CABACDataStore;
    }
  }
#else
  CABACDecoder()
    : m_CABACReaderStd(m_BinDecoderStd)
    , m_CABACReader{ &m_CABACReaderStd }
  {
#if JVET_AG0117_CABAC_SPATIAL_TUNING
    m_BinDecoderStd.initBufferer(CABAC_SPATIAL_MAX_BINS, Ctx::NumberOfContexts, CABAC_SPATIAL_MAX_BINS_PER_CTX);
#endif
  }
#endif
  //CABACDecoder() : m_CABACReaderStd(m_BinDecoderStd), m_CABACReader{ &m_CABACReaderStd } {}

  CABACReader *getCABACReader(BpmType id) { return m_CABACReader[id]; }

private:
  BinDecoder_Std          m_BinDecoderStd;
  CABACReader             m_CABACReaderStd;

  EnumArray<CABACReader*, BpmType> m_CABACReader;

#if JVET_Z0135_TEMP_CABAC
  CABACDataStore* m_CABACDataStore;
#endif
};

#endif
