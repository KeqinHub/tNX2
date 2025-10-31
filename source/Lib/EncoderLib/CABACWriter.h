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

/** \file     CABACWriter.h
 *  \brief    Writer for low level syntax
 */

#ifndef __CABACWRITER__
#define __CABACWRITER__

#include "CommonLib/BitStream.h"
#include "CommonLib/ContextModelling.h"
#include "BinEncoder.h"


//! \ingroup EncoderLib
//! \{


class EncCu;
class CABACWriter
{
public:
#if JVET_Z0135_TEMP_CABAC
  CABACWriter(BinEncIf& binEncoder, CABACDataStore* cabacDataStore) : m_binEncoder(binEncoder), m_bitstream(nullptr)
  {
    m_testCtx = m_binEncoder.getCtx();
    m_encCu = nullptr;
    m_CABACDataStore = cabacDataStore;
  }
#else
  CABACWriter(BinEncIf& binEncoder) : m_binEncoder(binEncoder), m_bitstream(nullptr)
  {
    m_testCtx = m_binEncoder.getCtx();
    m_encCu = nullptr;
  }
#endif

  virtual ~CABACWriter() {}

public:
#if JVET_AG0196_CABAC_RETRAIN
  void initCtxModels(Slice& slice);
#else
  void        initCtxModels(const Slice& slice);
#endif
#if JVET_AI0087_BTCUS_RESTRICTION
  bool         isLumaNonBoundaryCu(const Partitioner& partitioner, SizeType picWidth, SizeType picHeight);
  void         setBtFirstPart(Partitioner& partitioner, SizeType blockSize, PartSplit setValue);
#endif
  void        setEncCu(EncCu *pcEncCu) { m_encCu = pcEncCu; }
  SliceType   getCtxInitId              ( const Slice&                  slice );
  void        initBitstream(OutputBitstream *bitstream)
  {
    m_bitstream = bitstream;
    m_binEncoder.init(m_bitstream);
  }

  const Ctx &getCtx() const { return m_binEncoder.getCtx(); }
  Ctx       &getCtx() { return m_binEncoder.getCtx(); }

  void     start() { m_binEncoder.start(); }
  void     resetBits() { m_binEncoder.resetBits(); }
  uint64_t getEstFracBits() const { return m_binEncoder.getEstFracBits(); }
  uint32_t getNumBins() { return m_binEncoder.getNumBins(); }
  bool     isEncoding() { return m_binEncoder.isEncoding(); }
#if JVET_AG0117_CABAC_SPATIAL_TUNING
  void                  setBinBufferActive(bool b) { m_binEncoder.setBinBufferActive(b); }
  void                  setBinBuffer(BinStoreVector *bb) { m_binEncoder.setBinBuffer(bb); }
  const BinStoreVector *getBinBuffer()             const { return m_binEncoder.getBinBuffer(); }
  void                  updateCtxs(BinStoreVector *bb) { m_binEncoder.updateCtxs(bb); }
#endif
public:
  // slice segment data (clause 7.3.8.1)
  void        end_of_slice              ();

  // coding tree unit (clause 7.3.8.2)
  void coding_tree_unit(CodingStructure &cs, const UnitArea &area, EnumArray<int, ChannelType> &qps, unsigned ctuRsAddr,
                        bool skipSao = false, bool skipAlf = false);

  // sao (clause 7.3.8.3)
  void        sao                       ( const Slice&                  slice,    unsigned          ctuRsAddr );
  void        sao_block_params(const SAOBlkParam &saoPars, const BitDepths &bitDepths, const bool *sliceEnabled,
                               bool leftMergeAvail, bool aboveMergeAvail, bool onlyEstMergeInfo);
  void        sao_offset_params(const SAOOffset &ctbPars, ComponentID compID, bool sliceEnabled, int bitDepth);
#if JVET_V0094_AF0112_BILATERAL_FILTER
  void        bif                      ( const ComponentID compID, const Slice&                   slice, const BifParams& bifParams);
  void        bif                      ( const ComponentID compID, const Slice& slice, const BifParams& bifParams, unsigned ctuRsAddr);
#endif
#if CCSAO
  void        codeCcSaoControlIdc       ( uint8_t idcVal, CodingStructure &cs, const ComponentID compID, const int curIdx,
                                          const uint8_t *controlIdc, Position lumaPos, const int setNum );
#endif
  // coding (quad)tree (clause 7.3.8.4)
  void        coding_tree               ( const CodingStructure&        cs,       Partitioner&      pm,         CUCtx& cuCtx, Partitioner* pPartitionerChroma = nullptr, CUCtx* pCuCtxChroma = nullptr);
  void        split_cu_mode             ( const PartSplit               split,    const CodingStructure& cs,    Partitioner& pm 
#if JVET_AI0087_BTCUS_RESTRICTION
    , bool btUpdateInfo
#endif
  );
#if !INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
  void        mode_constraint           ( const PartSplit               split,    const CodingStructure& cs,    Partitioner& pm,    const ModeType modeType );
#endif

  // coding unit (clause 7.3.8.5)
  void        coding_unit               ( const CodingUnit&             cu,       Partitioner&      pm,         CUCtx& cuCtx );
  void        cu_skip_flag              ( const CodingUnit&             cu );
  void        pred_mode                 ( const CodingUnit&             cu );
  void        bdpcm_mode                ( const CodingUnit&             cu,       const ComponentID compID );
#if ENABLE_OBMC
  void        obmc_flag                 (const CodingUnit&              cu);
#endif
  void        cu_pred_data              ( const CodingUnit&             cu );
  void        cu_bcw_flag               ( const CodingUnit&             cu );
  void        extend_ref_line           (const PredictionUnit&          pu );
  void        extend_ref_line           (const CodingUnit&              cu );
#if TMRL
  void        cuTmrlFlag                ( const CodingUnit&             cu );
#if TMRL_CHROMA
  void        intraChromaTmrl           ( const PredictionUnit&         pu );
#endif
#endif
  void        intra_luma_pred_modes     ( const CodingUnit&             cu );
  void        intra_luma_pred_mode      ( const PredictionUnit&         pu );
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  void        cu_pnn_flag(const CodingUnit& cu);
#endif
#if TIMD
  void        cu_timd_flag              ( const CodingUnit&             cu );
  void        cu_timd_merge_flag        ( const CodingUnit&             cu );
#endif
#if SGPM
  void        sgpm_flag                 ( const CodingUnit&             cu );
#endif
  void        intra_chroma_pred_modes   ( const CodingUnit&             cu );
  void        intra_chroma_lmc_mode     ( const PredictionUnit&         pu );
  void        intra_chroma_pred_mode    ( const PredictionUnit&         pu );
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void        decoderDerivedCcpModes    ( const PredictionUnit&         pu );
#endif
#if INTRA_CHROMA_CCCM
  void        cccmFlag                  ( const PredictionUnit&         pu );
#endif
#if JVET_AD0188_CCP_MERGE || JVET_AG0154_DECODER_DERIVED_CCP_FUSION
  void        intraCcpMergeIndex          ( const PredictionUnit&         pu );
#endif
#if JVET_Z0050_CCLM_SLOPE
  void        cclmDelta                 (const PredictionUnit&         pu, int8_t delta);
  void        cclmDeltaSlope            (const PredictionUnit&         pu);
#endif
#if JVET_AA0126_GLM
  void        glmIdc                    ( const PredictionUnit&         pu );
#endif
#if JVET_AD0120_LBCCP
  void        lbccpFlag(const PredictionUnit &pu);
#endif
  void        cu_residual               ( const CodingUnit&             cu,       Partitioner&      pm,         CUCtx& cuCtx );
  void        rqt_root_cbf              ( const CodingUnit&             cu );
  void        adaptive_color_transform(const CodingUnit&             cu);
  void        sbt_mode                  ( const CodingUnit&             cu );
  void        end_of_ctu                ( const CodingUnit&             cu,       CUCtx&            cuCtx );
#if INTRA_TMP
  void        tmp_flag                  ( const CodingUnit& cu );
#endif
  void        mip_flag                  ( const CodingUnit&             cu );
  void        mip_pred_modes            ( const CodingUnit&             cu );
  void        mip_pred_mode             ( const PredictionUnit&         pu );
#if DIMD
  void        dimd_flag                 ( const CodingUnit&             cu );
  void        obic_flag                 ( const CodingUnit&             cu );
#endif
#if JVET_AK0059_MDIP
  void        mdip_flag                 ( const CodingUnit&             cu );
#endif
  void        cu_palette_info           ( const CodingUnit&             cu,       ComponentID       compBegin,     uint32_t numComp,          CUCtx&       cuCtx);
  void        cuPaletteSubblockInfo(const CodingUnit& cu, ComponentID compBegin, uint32_t numComp, int subSetId,
                                    uint32_t& prevRunPos, PLTRunMode& prevRunType);
  Pel         writePLTIndex             ( const CodingUnit&             cu,       uint32_t          idx,           PelBuf&  paletteIdx,       PLTtypeBuf&  paletteRunType, int         maxSymbol,   ComponentID compBegin );
#if EIP
  void        cu_eip_flag               ( const CodingUnit&             cu );
#endif
  // prediction unit (clause 7.3.8.6)
  void        prediction_unit           ( const PredictionUnit&         pu );
#if JVET_AC0104_IBC_BVD_PREDICTION
  void        mvsd_data                 ( const PredictionUnit&         pu );
#endif
  void        merge_flag                ( const PredictionUnit&         pu );
  void        merge_data                ( const PredictionUnit&         pu );
  void        affine_flag               ( const CodingUnit&             cu );
  void        subblock_merge_flag       ( const CodingUnit&             cu );
  void        merge_idx                 ( const PredictionUnit&         pu );
#if GPM_BASE_CHANGE
  void        geo_merge_idx_1part       ( const PredictionUnit&         pu,  const int mergeIdx, const int maxCand
#if GPM_EXTENSION
                                        , bool isAffine = false
#endif
                                        );
#endif
#if GPM_EXTENSION
  void        geo_mmvd_idx              (const PredictionUnit& pu, uint8_t partIdx);
#endif
#if ADAPT_DMVR
  void        bm_merge_flag             (const PredictionUnit&         pu);
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
  void        affBmFlag                 ( const PredictionUnit&         pu );
#endif
  void        mmvd_merge_idx(const PredictionUnit&         pu);
#if AFFINE_MMVD
  void        affine_mmvd_data          ( const PredictionUnit&         pu );
#endif
  void        imv_mode                  ( const CodingUnit&             cu );
  void        affine_amvr_mode          ( const CodingUnit&             cu );
  void        inter_pred_idc            ( const PredictionUnit&         pu );
  void        ref_idx                   ( const PredictionUnit&         pu,       RefPicList        eRefList );
  void        mvp_flag                  ( const PredictionUnit&         pu,       RefPicList        eRefList );

  void        ciip_flag(const PredictionUnit &pu
#if CIIP_EXTENSION || JVET_AG0135_AFFINE_CIIP
                      , bool parseFlag = true
#endif
  );
#if JVET_AG0135_AFFINE_CIIP
  void        ciipAffineFlag         ( const PredictionUnit&         pu );
#endif
  void        smvd_mode              ( const PredictionUnit&         pu );
#if JVET_AG0098_AMVP_WITH_SBTMVP
  void        amvpSbTmvpFlag            ( const PredictionUnit&         pu );
  void        amvpSbTmvpMvdCoding       ( const PredictionUnit&         pu );
#endif
#if MULTI_HYP_PRED
  void        ref_idx_mh(const int                     numRef, const int         refIdx);
  void        mh_pred_data(const PredictionUnit&         pu);
#endif
#if AMVP_MERGE_MODE
  void        amvpMerge_mode(const PredictionUnit&         pu);
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
  void        ibcBiPredictionFlag       ( const PredictionUnit&         pu );
  void        ibcMergeIdx1              ( const PredictionUnit&         pu );
#endif
#if JVET_AA0061_IBC_MBVD
  void        ibcMbvdData               ( const PredictionUnit&         pu );
#endif
#if JVET_AC0112_IBC_CIIP
  void        ibcCiipFlag               ( const PredictionUnit&         pu );
  void        ibcCiipIntraIdx           ( const PredictionUnit&         pu );
#endif
#if JVET_AC0112_IBC_GPM
  void        ibcGpmFlag                ( const PredictionUnit&         pu );
  void        ibcGpmMergeIdx            ( const PredictionUnit&         pu );
  void        ibcGpmAdaptBlendIdx       ( const int idx );
#endif
#if JVET_AC0112_IBC_LIC
  void        ibcLicFlag              (const CodingUnit& cu );
#endif

#if GPM_BASE_CHANGE
  uint64_t    geo_mode_est(const TempCtx& ctxStart, const int geoMode);
  uint64_t    geo_mergeIdx_est(const TempCtx& ctxStart, const int candIdx, const int maxNumGeoCand
#if GPM_EXTENSION
    , int isAffine = 0
#endif
  );

#if GPM_EXTENSION
  void        geoAdaptiveBlendingIdx(const int idx, const PredictionUnit& pu);
  uint64_t    geo_intraFlag_est(const TempCtx& ctxStart, const int flag);
  uint64_t    geo_intraIdx_est(const int intraIdx);

  uint64_t    geo_mmvdFlag_est(const TempCtx& ctxStart, const int flag);
  uint64_t    geo_mmvdIdx_est(const TempCtx& ctxStart, const int mmvdIdx, const bool extMMVD);

  uint64_t    geo_affFlag_est(const TempCtx& ctxStart, const int flag, int ctxOffset);
#endif
#endif

  // transform tree (clause 7.3.8.8)
  void        transform_tree            ( const CodingStructure&        cs,       Partitioner&      pm,     CUCtx& cuCtx,                         const PartSplit ispType = TU_NO_ISP, const int subTuIdx = -1 
#if JVET_AE0102_LFNST_CTX
    , const bool codeTuCoeff = false
#endif 
  );
  void cbf_comp(bool cbf, const CompArea &area, unsigned depth, bool prevCbf, BdpcmMode bdpcmMode);

  // mvd coding (clause 7.3.8.9)
  void        mvd_coding                ( const PredictionUnit& pu, Mv mvd, int amvr 
#if JVET_AA0070_RRIBC
                                        , const int rribc_flip_type = 0
#endif
  );

#if JVET_Z0131_IBC_BVD_BINARIZATION || JVET_AC0104_IBC_BVD_PREDICTION
  // bvd coding
  void        bvdCoding                 ( Mv mvd, int amvr
#if JVET_AC0104_IBC_BVD_PREDICTION
                                        , const bool useBvdPred = true
#endif
#if JVET_AA0070_RRIBC
                                        , const int rribcFlipType = 0
#endif
                                        );
  void        xWriteBvdContext          ( unsigned uiSymbol, unsigned ctxT, int offset, int param );
#endif
#if JVET_AC0104_IBC_BVD_PREDICTION
  void        bvdCodingRemainder        ( const Mv& rMvd, const MvdSuffixInfo& si, int8_t imv );
  unsigned    xWriteBvdContextPrefix    ( unsigned uiSymbol, unsigned ctxT, int offset, int param );
  void        xWriteBvdContextSuffix    ( unsigned uiSymbol, int param, int paramUpdated, int numSkipMSB );
#endif

#if JVET_AC0104_IBC_BVD_PREDICTION
    void      mvsdIdxFunc               ( const PredictionUnit &pu, RefPicList eRefList );
#endif

  // transform unit (clause 7.3.8.10)
  void        transform_unit            ( const TransformUnit&          tu,       CUCtx&            cuCtx,  Partitioner& pm,       const int subTuCounter = -1 
#if JVET_AE0102_LFNST_CTX
    , const bool codeTuCoeff = false
#endif
  );
  void        cu_qp_delta               ( const CodingUnit&             cu,       int               predQP, const int8_t qp );
  void        cu_chroma_qp_offset       ( const CodingUnit&             cu );

  // residual coding (clause 7.3.8.11)
  void        residual_coding           ( const TransformUnit&          tu,       ComponentID       compID, CUCtx* cuCtx = nullptr 
#if JVET_AE0102_LFNST_CTX  
    , const bool codeTuCoeff = false
#endif 
  );
  void        ts_flag                   ( const TransformUnit&          tu,       ComponentID       compID );
  void        mts_idx                   ( const CodingUnit&             cu,       CUCtx*            cuCtx  );
  void        residual_lfnst_mode       ( const CodingUnit&             cu,       CUCtx&            cuCtx );
  void        last_sig_coeff            ( CoeffCodingContext&           cctx,     const TransformUnit& tu, ComponentID       compID );
#if TCQ_8STATES
#if JVET_AE0102_LFNST_CTX 
  void        residual_coding_subblock(CoeffCodingContext& cctx, const TCoeff* coeff, const uint64_t stateTransTable, int& state, int lfnstIdx = -1);
#else
  void        residual_coding_subblock(CoeffCodingContext& cctx, const TCoeff* coeff, const uint64_t stateTransTable, int& state);
#endif
#else
#if JVET_AE0102_LFNST_CTX 
  void        residual_coding_subblock(CoeffCodingContext& cctx, const TCoeff* coeff, const int stateTransTable, int& state, int lfnstIdx = -1);
#else
  void        residual_coding_subblock  ( CoeffCodingContext&           cctx,     const TCoeff*     coeff, const int stateTransTable, int& state );
#endif
#endif
  void        residual_codingTS         ( const TransformUnit&          tu,       ComponentID       compID );
  void        residual_coding_subblockTS( CoeffCodingContext&           cctx,     const TCoeff*     coeff, unsigned (&RiceBit)[8], int riceParam, bool ricePresentFlag);
  void        joint_cb_cr               ( const TransformUnit&          tu,       const int cbfMask );
#if SIGN_PREDICTION
  void        codePredictedSigns        ( const TransformUnit&          tu,       ComponentID       compID );
#endif


  void        codeAlfCtuEnableFlags     ( CodingStructure& cs, ChannelType channel, AlfParam* alfParam);
  void        codeAlfCtuEnableFlags     ( CodingStructure& cs, ComponentID compID, AlfParam* alfParam);
  void        codeAlfCtuEnableFlag      ( CodingStructure& cs, uint32_t ctuRsAddr, const int compIdx, AlfParam* alfParam );
#if ALF_IMPROVEMENT
  void        codeAlfCtuFilterIndex(CodingStructure& cs, uint32_t ctuRsAddr, AlfMode m);
#else
  void        codeAlfCtuFilterIndex(CodingStructure& cs, uint32_t ctuRsAddr, bool alfEnableLuma);
#endif

  void        codeAlfCtuAlternatives     ( CodingStructure& cs, ChannelType channel, AlfParam* alfParam);
  void        codeAlfCtuAlternatives     ( CodingStructure& cs, ComponentID compID, AlfParam* alfParam);
#if ALF_IMPROVEMENT
  void        codeAlfCtuAlternative( CodingStructure& cs, uint32_t ctuRsAddr, const int compIdx, int numAlts, int altIdx );
#else
  void        codeAlfCtuAlternative( CodingStructure &cs, uint32_t ctuRsAddr, const int compIdx, const AlfParam *alfParam = nullptr );
#endif
  void codeCcAlfFilterControlIdc(uint8_t idcVal, CodingStructure &cs, const ComponentID compID, const int curIdx,
                                 const uint8_t *filterControlIdc, Position lumaPos, const int filterCount);
#if NN_LF_UNIFIED
  void writeNnlfUnifiedParameters(const CodingStructure &cs);
#if JVET_AK0093_NON_NORMATIVE_TDO
  void computeCostNnlfUnifiedParameters(const CodingStructure& cs, const std::vector<int>& bsFilteringBlocks);
#endif
#endif
#if JVET_AK0065_TALF
  void codeTAlfFilterControlIdc(TAlfCtbParam curControl, CodingStructure& cs, const ComponentID compID, const int curIdx, const TAlfCtbParam* filterControlIdc, Position lumaPos, const int filterCount, const int numSets, const bool newFilters);
#endif
#if JVET_AL0153_ALF_CCCM
  void        lfCccm                    ( const CodingStructure& cs, const uint32_t ctuRsAddr );
#endif
#if JVET_AA0070_RRIBC
  void        rribc_data                ( const CodingUnit &cu);
#endif
#if INTER_LIC
  void        cu_lic_flag              ( const CodingUnit& cu );
#endif
#if INTER_CCCM
  void        interCccm                (const TransformUnit& tu);
#endif
#if JVET_Z0135_TEMP_CABAC
  CABACDataStore* m_CABACDataStore;
#endif

#if JVET_AA0070_RRIBC
  void        rribcData                 ( const CodingUnit &cu);
#endif

private:
  void        unary_max_symbol          ( unsigned symbol, unsigned ctxId0, unsigned ctxIdN, unsigned maxSymbol );
  void        unary_max_eqprob          ( unsigned symbol,                                   unsigned maxSymbol );
  void        exp_golomb_eqprob         ( unsigned symbol, unsigned count );

  void        xWriteTruncBinCode(uint32_t symbol, uint32_t numSymbols);
  void        codeScanRotationModeFlag   ( const CodingUnit& cu,     ComponentID compBegin);
  void        xEncodePLTPredIndicator    ( const CodingUnit& cu,     uint32_t    maxPltSize, ComponentID compBegin);
private:
  BinEncIf         &m_binEncoder;
  OutputBitstream  *m_bitstream;
  Ctx               m_testCtx;
  EncCu            *m_encCu;
  ScanElement*      m_scanOrder;
};



class CABACEncoder
{
public:
#if JVET_Z0135_TEMP_CABAC
  CABACEncoder()
    : m_CABACWriterStd(m_BinEncoderStd, nullptr)
    , m_CABACEstimatorStd(m_BitEstimatorStd, nullptr)
    , m_CABACWriter{ &m_CABACWriterStd }
    , m_CABACEstimator{ &m_CABACEstimatorStd }
    , m_CABACDataStore(nullptr)
  {
    m_CABACDataStore = new CABACDataStore;

    m_CABACWriterStd.m_CABACDataStore = m_CABACDataStore;
    m_CABACEstimatorStd.m_CABACDataStore = m_CABACDataStore;


    for (int i = 0; i < to_underlying(BpmType::NUM) - 1; i++)
    {
      m_CABACWriter[BpmType(i)]->m_CABACDataStore = m_CABACDataStore;
      m_CABACEstimator[BpmType(i)]->m_CABACDataStore = m_CABACDataStore;
    }
#if JVET_AG0117_CABAC_SPATIAL_TUNING
    m_BinEncoderStd.initBufferer(CABAC_SPATIAL_MAX_BINS, Ctx::NumberOfContexts, CABAC_SPATIAL_MAX_BINS_PER_CTX);
    m_BitEstimatorStd.initBufferer(CABAC_SPATIAL_MAX_BINS, Ctx::NumberOfContexts, CABAC_SPATIAL_MAX_BINS_PER_CTX);
#endif
  }

  virtual ~CABACEncoder()
  {
    if (m_CABACDataStore)
    {
      delete m_CABACDataStore;
    }
  }
#else
  CABACEncoder()
    : m_CABACWriterStd(m_BinEncoderStd)
    , m_CABACEstimatorStd(m_BitEstimatorStd)
    , m_CABACWriter{ &m_CABACWriterStd, }
    , m_CABACEstimator{ &m_CABACEstimatorStd }
  {
#if JVET_AG0117_CABAC_SPATIAL_TUNING
    m_BinEncoderStd.initBufferer(CABAC_SPATIAL_MAX_BINS, Ctx::NumberOfContexts, CABAC_SPATIAL_MAX_BINS_PER_CTX);
    m_BitEstimatorStd.initBufferer(CABAC_SPATIAL_MAX_BINS, Ctx::NumberOfContexts, CABAC_SPATIAL_MAX_BINS_PER_CTX);
#endif
  }
#endif

  CABACWriter *getCABACWriter(const SPS *sps) { return m_CABACWriter[BpmType::STD]; }
  CABACWriter *getCABACEstimator(const SPS *sps) { return m_CABACEstimator[BpmType::STD]; }

private:
  BinEncoder_Std      m_BinEncoderStd;
  BitEstimator_Std    m_BitEstimatorStd;
  CABACWriter         m_CABACWriterStd;
  CABACWriter         m_CABACEstimatorStd;

  EnumArray<CABACWriter*, BpmType> m_CABACWriter;
  EnumArray<CABACWriter*, BpmType> m_CABACEstimator;

#if JVET_Z0135_TEMP_CABAC
  CABACDataStore* m_CABACDataStore;
#endif
};

//! \}

#endif //__CABACWRITER__
