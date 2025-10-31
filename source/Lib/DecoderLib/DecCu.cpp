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

/** \file     DecCu.cpp
    \brief    CU decoder class
*/

#include "DecCu.h"

#include "CommonLib/InterPrediction.h"
#include "CommonLib/IntraPrediction.h"
#include "CommonLib/Picture.h"
#include "CommonLib/UnitTools.h"

#include "CommonLib/dtrace_buffer.h"

#if RExt__DECODER_DEBUG_TOOL_STATISTICS
#include "CommonLib/CodingStatistics.h"
#endif
#if K0149_BLOCK_STATISTICS
#include "CommonLib/ChromaFormat.h"
#include "CommonLib/dtrace_blockstatistics.h"
#endif

//! \ingroup DecoderLib
//! \{

// ====================================================================================================================
// Constructor / destructor / create / destroy
// ====================================================================================================================

DecCu::DecCu() : m_tmpStorageCtu(nullptr) {}

DecCu::~DecCu()
{
}

void DecCu::init( TrQuant* pcTrQuant, IntraPrediction* pcIntra, InterPrediction* pcInter)
{
  m_pcTrQuant       = pcTrQuant;
  m_pcIntraPred     = pcIntra;
  m_pcInterPred     = pcInter;
}

void DecCu::initDecCuReshaper(Reshape* pcReshape, ChromaFormat chromaFormatIdc)
{
  m_pcReshape = pcReshape;
  if (m_tmpStorageCtu == nullptr)
  {
    m_tmpStorageCtu = new PelStorage;
    m_tmpStorageCtu->create(UnitArea(chromaFormatIdc, Area(0, 0, MAX_CU_SIZE, MAX_CU_SIZE)));
  }

}
void DecCu::destoryDecCuReshaprBuf()
{
  if (m_tmpStorageCtu)
  {
    m_tmpStorageCtu->destroy();
    delete m_tmpStorageCtu;
    m_tmpStorageCtu = nullptr;
  }
}

// ====================================================================================================================
// Public member functions
// ====================================================================================================================

void DecCu::decompressCtu( CodingStructure& cs, const UnitArea& ctuArea )
{
  const int maxNumChannelType = isChromaEnabled(cs.pcv->chrFormat) && CS::isDualITree(cs) ? 2 : 1;

  if (cs.resetIBCBuffer)
  {
    m_pcInterPred->resetIBCBuffer(cs.pcv->chrFormat, cs.slice->getSPS()->getMaxCUHeight());
    cs.resetIBCBuffer = false;
  }
#if JVET_Z0153_IBC_EXT_REF && !JVET_AJ0172_IBC_ITMP_ALIGN_REF_AREA
  else
  {
    const int ctuSize = cs.slice->getSPS()->getMaxCUHeight();
    m_pcInterPred->resetVPDUforIBC(cs.pcv->chrFormat, ctuSize, ctuSize, ctuArea.Y().x, ctuArea.Y().y);
  }
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED 
  m_pcIntraPred->resetCuData();
#endif
#if INTER_CCCM || INTRA_OBMC
  m_pcInterPred->setIntraPrediction(m_pcIntraPred);
#endif
#if JVET_AH0200_INTRA_TMP_BV_REORDER
  m_pcIntraPred->setInterPrediction(m_pcInterPred);
#endif
  for( int ch = 0; ch < maxNumChannelType; ch++ )
  {
    const ChannelType chType = ChannelType( ch );
    Position prevTmpPos;
    prevTmpPos.x = -1; prevTmpPos.y = -1;

    for( auto &currCU : cs.traverseCUs( CS::getArea( cs, ctuArea, chType ), chType ) )
    {
#if INTRA_OBMC
      m_pcInterPred->setDIMDForOBMC(false);
      m_pcInterPred->setModeGetCheck(0, false);
      m_pcInterPred->setModeGetCheck(1, false);
      m_pcInterPred->setClearModeBuf(0);
      m_pcInterPred->setClearModeBuf(1);
#endif
      CHECK(!currCU.firstPU, "Expected PU initialized for CU at this point");
#if DIMD || TMRL
      PredictionUnit& pu = *currCU.firstPU;
#endif

#if INTER_LIC
      m_pcInterPred->resetFillLicTpl();
#endif

#if !REMOVE_VPDU
      if(currCU.Y().valid())
      {
        const int vSize = std::min<int>(VPDU_SIZE, cs.slice->getSPS()->getMaxCUHeight());
        if((currCU.Y().x % vSize) == 0 && (currCU.Y().y % vSize) == 0)
        {
          for(int x = currCU.Y().x; x < currCU.Y().x + currCU.Y().width; x += vSize)
          {
            for(int y = currCU.Y().y; y < currCU.Y().y + currCU.Y().height; y += vSize)
            {
              m_pcInterPred->resetVPDUforIBC(cs.pcv->chrFormat, cs.slice->getSPS()->getMaxCUHeight(), vSize,
                                             x + IBC_BUFFER_SIZE / cs.slice->getSPS()->getMaxCUHeight() / 2, y);
            }
          }
        }
      }
#endif
#if ENABLE_OBMC
      m_pcInterPred->m_neighbSccChecked = false;
#endif
#if INTRA_OBMC
      m_pcInterPred->m_obmcLoadIntraPred = false;
#endif
      if (!CU::isIntra(currCU) && !CU::isPLT(currCU) && currCU.Y().valid())
      {
        xDeriveCuMvs(currCU);
#if K0149_BLOCK_STATISTICS
        if(currCU.geoFlag)
        {
          storeGeoMergeCtx(m_geoMrgCtx);
        }
#endif
      }
      switch( currCU.predMode )
      {
      case MODE_INTER:
      case MODE_IBC:
        xReconInter( currCU );
        break;
      case MODE_PLT:
      case MODE_INTRA:
        {
#if (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
        if (currCU.dimdFlag || currCU.sgpmFlag || (chType == ChannelType::LUMA && currCU.tmpFlag))
        {
          m_pcIntraPred->m_bvBasedMergeCandidates.clear();
#if JVET_AH0200_INTRA_TMP_BV_REORDER
          m_pcIntraPred->m_sgpmMvBasedMergeCandidates.clear();
#endif

          PU::getItmpMergeCandidate(*currCU.firstPU, m_pcIntraPred->m_bvBasedMergeCandidates
#if JVET_AH0200_INTRA_TMP_BV_REORDER
            , m_pcIntraPred->m_sgpmMvBasedMergeCandidates
#endif        
          );
          if (currCU.sgpmFlag && m_pcIntraPred->m_sgpmMvBasedMergeCandidates.size()>0) {
            std::cout << "";
          }
        }
#endif
#if DIMD
          if (currCU.dimdFlag && currCU.chType == ChannelType::LUMA)
          {
            const CompArea &area = currCU.Y();
            IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
            pu.intraDir[ChannelType::LUMA] = currCU.dimdInfo.dimdModes[0];
#if JVET_AG0146_DIMD_ITMP_IBC
            m_pcIntraPred->getBestNonAnglularMode(currCU.cs->picture->getRecoBuf(area), area, currCU, m_pcIntraPred->m_bvBasedMergeCandidates);
#endif
            if (currCU.obicFlag)
            {
              m_pcIntraPred->deriveObicMode(currCU);
              pu.intraDir[ChannelType::LUMA] = currCU.obicInfo.obicModes[0];
            }
          }
#endif
#if TIMD
          if (currCU.timdFlag)
          {
            PredictionUnit *pu = currCU.firstPU;
            const CompArea &area = currCU.Y();
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
            if (currCU.cs->sps->getImplicitMtsIntraEnabled())
            {
              IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
            }
#endif
            if (currCU.timdMrg)
            {
              m_pcIntraPred->deriveTimdMergeModes(currCU.cs->picture->getRecoBuf(area), area, currCU);
              CHECK(currCU.timdMrgList[currCU.timdMrg - 1].modes[0] < 0, "Wrong timd-merge mode!");
              pu->intraDir[ChannelType::LUMA] = currCU.timdMrgList[currCU.timdMrg - 1].modes[0];
              currCU.timdInfo.modes[0] = currCU.timdMrgList[currCU.timdMrg - 1].modes[0]; // temporary
            }
            else
            {
#if SECONDARY_MPM && DIMD
              IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
#endif
              currCU.timdInfo.modes[0] = m_pcIntraPred->deriveTimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
              pu->intraDir[ChannelType::LUMA] = currCU.timdInfo.modes[0];
              m_pcTrQuant->getTrTypes(*currCU.firstTU, COMPONENT_Y, currCU.timdInfo.trType[0], currCU.timdInfo.trType[1]);
            }
          }
#endif
#if TMRL
          if (currCU.tmrlFlag)
          {
            const CompArea& area = currCU.Y();
#if SECONDARY_MPM && DIMD
            IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
#endif
            m_pcIntraPred->getTmrlList(currCU);
            pu.multiRefIdx = m_pcIntraPred->m_tmrlList[currCU.tmrlListIdx].multiRefIdx;
            pu.intraDir[ChannelType::LUMA] = m_pcIntraPred->m_tmrlList[currCU.tmrlListIdx].intraDir;
          }
#endif
#if JVET_AK0059_MDIP
          if (currCU.mdipFlag)
          {
            PredictionUnit *pu   = currCU.firstPU;
            const CompArea &area = currCU.Y();
            m_pcIntraPred->deriveMdipMode(currCU.cs->picture->getRecoBuf(area), area, currCU, false);
            pu->intraDir[ChannelType::LUMA] = currCU.mdipMode;
          }
#endif
#if SGPM
          if (currCU.sgpmFlag)
          {
            PredictionUnit* pu = currCU.firstPU;
            const CompArea& area = currCU.Y();

#if DIMD
            IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
#endif

#if TIMD
            if (PU::sgpmUsesTIMD(*pu))
            {
              m_pcIntraPred->deriveTimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU, false, true);
            }
#endif

            m_pcIntraPred->deriveSgpmModeOrdered(currCU.cs->picture->getRecoBuf(area), area, currCU);

            pu->intraDir[ChannelType::LUMA] = currCU.sgpmList[currCU.sgpmIdx].mode0;
            pu->intraDir1[ChannelType::LUMA] = currCU.sgpmList[currCU.sgpmIdx].mode1;
          }
#endif
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
          if (currCU.cs->sps->getImplicitMtsIntraEnabled() && currCU.chType == ChannelType::LUMA && !currCU.dimdFlag
#if TIMD
            && !currCU.timdFlag
#endif
#if SGPM
            && !currCU.sgpmFlag
#endif
            && !currCU.firstPU->parseLumaMode)
          {
            const CompArea &area = currCU.Y();
            IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
          }
#endif

          //redo prediction dir derivation
          if (currCU.firstPU->parseLumaMode)
          {
#if SECONDARY_MPM && DIMD
            const CompArea& area = currCU.Y();
            IntraPrediction::deriveDimdMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
#endif
#if JVET_AK0059_MDIP
            if(CU::allowMdip(currCU))
            {
              m_pcIntraPred->deriveMdipMode(currCU.cs->picture->getRecoBuf(area), area, currCU);
            }
#endif
#if SECONDARY_MPM
            uint8_t mpmPred[NUM_MOST_PROBABLE_MODES];  // mpm_idx / rem_intra_luma_pred_mode
            uint8_t nonMpmPred[NUM_NON_MPM_MODES];  // mpm_idx / rem_intra_luma_pred_mode
#if JVET_AD0085_MPM_SORTING
#if PDP
            bool enablePlanarSort = false;
            enablePlanarSort      = PU::determinePDPTemp(*currCU.firstPU);
#if JVET_AL0125_IMPROVEMENT_ON_MPM
            bool planarDisable = false;
            if (currCU.slice->getPnnMode() && IntraPredictionNN::hasPnnPrediction(currCU))
            {
              planarDisable = true;
            }
            if (PU::allowMPMSorted(*currCU.firstPU)
                && !(currCU.firstPU->mpmFlag && currCU.firstPU->intraPredIdx == 0
                && !(enablePlanarSort || planarDisable)))
#else
            if (PU::allowMPMSorted(*currCU.firstPU)
                && !(currCU.firstPU->mpmFlag && currCU.firstPU-> intraPredIdx == 0 && !enablePlanarSort))
#endif
#else
            if (PU::allowMPMSorted(*currCU.firstPU) && !(currCU.firstPU->mpmFlag && currCU.firstPU->intraPredIdx == 0))
#endif
            {
              PU::getIntraMPMs(*currCU.firstPU, mpmPred, nonMpmPred
#if PDP
                             , true
                             , true
#endif
#if JVET_AD0085_MPM_SORTING || PDP
                             , m_pcIntraPred
#endif
              );
            }
            else
            {
#endif
              PU::getIntraMPMs(*currCU.firstPU, mpmPred, nonMpmPred
#if PDP
                               , true
                               , false
#endif
#if JVET_AD0085_MPM_SORTING || PDP

                               , m_pcIntraPred
#endif
              );
            
#if JVET_AD0085_MPM_SORTING            
            }
#endif
            if (currCU.firstPU->mpmFlag || currCU.firstPU->secondMpmFlag)
#else
            unsigned int mpmPred[NUM_MOST_PROBABLE_MODES];  // mpm_idx / rem_intra_luma_pred_mode
            PU::getIntraMPMs(*currCU.firstPU, mpmPred);
            if (currCU.firstPU->mpmFlag)
#endif
            {
              currCU.firstPU->intraDir[ChannelType::LUMA] = mpmPred[currCU.firstPU->intraPredIdx];
            }
            else
            {
#if SECONDARY_MPM
              currCU.firstPU->intraDir[ChannelType::LUMA] = nonMpmPred[currCU.firstPU->intraPredIdx];
#else
              //postponed sorting of MPMs (only in remaining branch)
              std::sort(mpmPred, mpmPred + NUM_MOST_PROBABLE_MODES);
              unsigned ipred_mode = currCU.firstPU->intraPredIdx;

              for (uint32_t i = 0; i < NUM_MOST_PROBABLE_MODES; i++)
              {
                ipred_mode += (ipred_mode >= mpmPred[i]);
              }
              currCU.firstPU->intraDir[ChannelType::LUMA] = ipred_mode;
#endif
            }
          }
#if !JVET_AH0136_CHROMA_REORDERING
          if (currCU.firstPU->parseChromaMode)
          {
            unsigned chromaCandModes[NUM_CHROMA_MODE];
            PU::getIntraChromaCandModes(*currCU.firstPU, chromaCandModes);

            CHECK(currCU.firstPU->candId >= NUM_CHROMA_MODE, "Chroma prediction mode index out of bounds");
            CHECK(PU::isLMCMode(chromaCandModes[currCU.firstPU->candId]), "The intra dir cannot be LM_CHROMA for this path");
            CHECK(chromaCandModes[currCU.firstPU->candId] == DM_CHROMA_IDX, "The intra dir cannot be DM_CHROMA for this path");

            currCU.firstPU->intraDir[ChannelType::CHROMA] = chromaCandModes[currCU.firstPU->candId];
          }
#endif
#if JVET_AK0217_INTRA_MTSS
          if (currCU.firstTU->mdirIdx[COMPONENT_Y])
          {
            const CompArea& area = currCU.Y();
            IntraPrediction::deriveDimdModeList(currCU.cs->picture->getRecoBuf(area), area, currCU, currCU.candModeListForTransformMtss, currCU.candCostListForTransformMtss);
          }
#endif
          xReconIntraQT( currCU );
#if JVET_AD0188_CCP_MERGE
          CU::saveModelsInHCCP(currCU);
#endif

#if INTRA_TMP
          if (currCU.tmpFlag)
          {
            CU::saveMotionForHmvp(currCU);
          }
#endif
#if EIP
          CU::saveModelsInHEIP(currCU);
#endif
          break;
        }
      default:
        THROW( "Invalid prediction mode" );
        break;
      }
      m_pcInterPred->xFillIBCBuffer(currCU);
#if ENABLE_TRACING //pred samples trace
      {
        bool chromaValid = currCU.Cb().valid() && currCU.Cr().valid();
        bool lumaValid   = currCU.Y().valid();
        for( uint32_t c = 0; c < MAX_NUM_COMPONENT; c++ )
        {
          const ComponentID compID = ComponentID( c );
          if((compID == COMPONENT_Y && !lumaValid) || 
             (compID != COMPONENT_Y && !chromaValid))
          {
            continue;
          }          
          const CompArea&   compArea = currCU.blocks[compID];
          const CPelBuf predPel = cs.picture->getPredBuf( compArea );
          DTRACE_PEL_BUF(D_PRED_SAMPLES, predPel, currCU, currCU.predMode, compID);
        }
      }
#endif
      DTRACE_BLOCK_REC( cs.picture->getRecoBuf( currCU ), currCU, currCU.predMode );
#if NNVC_USE_PRED
      cs.getPredBufCustom(currCU).copyFrom(cs.getPredBuf(currCU));
#endif
    }
  }
#if K0149_BLOCK_STATISTICS
  getAndStoreBlockStatistics(cs, ctuArea);
#endif
}

// ====================================================================================================================
// Protected member functions
// ====================================================================================================================

void DecCu::xIntraRecBlk(TransformUnit& tu, const ComponentID compID)
{
  if (!tu.blocks[compID].valid())
  {
    return;
  }

  CodingStructure &cs = *tu.cs;
  const CompArea &area = tu.blocks[compID];
#if SIGN_PREDICTION
  const bool  isJCCR = tu.jointCbCr && isChroma(compID);
  const CompArea &areaCr = tu.blocks[isJCCR ? COMPONENT_Cr : compID];
#endif

  const ChannelType chType = toChannelType(compID);

  PelBuf piPred = cs.getPredBuf(area);
#if NNVC_USE_PRED
  PelBuf piPredCustom = cs.getPredBufCustom(area);
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP || JVET_AH0136_CHROMA_REORDERING
  PredictionUnit &pu = *tu.cs->getPU(area.pos(), chType);
#else
  const PredictionUnit &pu = *tu.cs->getPU(area.pos(), chType);
#endif
#if DIMD
#if EIP
  if (pu.parseChromaMode && compID == COMPONENT_Cb && !CS::isDualITree(cs))
  {
    unsigned chromaCandModes[NUM_CHROMA_MODE];
    PU::getIntraChromaCandModes(pu, chromaCandModes);
    pu.intraDir[ChannelType::CHROMA] = chromaCandModes[pu.candId];
  }
#endif
  bool shouldDeriveDimdChroma = pu.intraDir[ChannelType::CHROMA] == DIMD_CHROMA_IDX;
#if TMRL_CHROMA
  shouldDeriveDimdChroma |= pu.chromaTmrlFlag;
#endif
#if JVET_AH0136_CHROMA_REORDERING
  shouldDeriveDimdChroma |= (pu.cs->sps->getUseChromaReordering() && !PU::isLMCMode(pu.intraDir[ChannelType::CHROMA]) && pu.cu->bdpcmModeChroma == BdpcmMode::NONE && CS::isDualITree(*pu.cs) && pu.cs->slice->isIntra());
#endif
  if (shouldDeriveDimdChroma && compID == COMPONENT_Cb)
  {
    CompArea areaCb = pu.Cb();
    CompArea areaCr = pu.Cr();
    CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, areaCb.lumaPos(), recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, areaCb.size()));
    IntraPrediction::deriveDimdChromaMode(cs.picture->getRecoBuf(lumaArea), cs.picture->getRecoBuf(areaCb), cs.picture->getRecoBuf(areaCr), lumaArea, areaCb, areaCr, *pu.cu);
  }
#else
#if EIP
  if (pu.parseChromaMode && compID == COMPONENT_Cb && !CS::isDualITree(cs))
  {
    unsigned chromaCandModes[NUM_CHROMA_MODE];
    PU::getIntraChromaCandModes(pu, chromaCandModes);
    pu.intraDir[ChannelType::CHROMA] = chromaCandModes[pu.candId];
  }
#endif
#endif
#if TMRL_CHROMA
  if (pu.chromaTmrlFlag && compID == COMPONENT_Cb && CS::isDualITree(cs))
  {
    CompArea areaCb = pu.Cb();
    CompArea areaCr = pu.Cr();
    CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, areaCb.lumaPos(), recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, areaCb.size()));
    m_pcIntraPred->getChromaTmrlList(cs.picture->getRecoBuf(lumaArea), cs.picture->getRecoBuf(areaCb), cs.picture->getRecoBuf(areaCr), lumaArea, areaCb, areaCr, *pu.cu, pu, m_pcInterPred);
    pu.chromaMrlIdx = m_pcIntraPred->m_chromaTmrlList[pu.chromaTmrlIdx].multiRefIdx;
    pu.intraDir[ChannelType::CHROMA] = m_pcIntraPred->m_chromaTmrlList[pu.chromaTmrlIdx].intraDir;
    CHECK(pu.intraDir[ChannelType::CHROMA] >= NUM_LUMA_MODE, "error intra mode")
  }
#endif
#if JVET_AH0136_CHROMA_REORDERING
#if TMRL_CHROMA
  if (compID == COMPONENT_Cb && pu.cs->sps->getUseChromaReordering() && !PU::isLMCMode(pu.intraDir[ChannelType::CHROMA]) && pu.cu->bdpcmModeChroma == BdpcmMode::NONE && CS::isDualITree(*pu.cs) && pu.cs->slice->isIntra() && !pu.chromaTmrlFlag)
#else
  if (compID == COMPONENT_Cb && pu.cs->sps->getUseChromaReordering() && !PU::isLMCMode(pu.intraDir[ChannelType::CHROMA]) && pu.cu->bdpcmModeChroma == BdpcmMode::NONE && CS::isDualITree(*pu.cs) && pu.cs->slice->isIntra())
#endif
  {
    CompArea areaCb = pu.Cb();
    CompArea areaCr = pu.Cr();
    CompArea lumaArea = CompArea(COMPONENT_Y, pu.chromaFormat, areaCb.lumaPos(), recalcSize(pu.chromaFormat, ChannelType::CHROMA, ChannelType::LUMA, areaCb.size()));
    m_pcIntraPred->deriveNonCcpChromaModes(pu.cs->picture->getRecoBuf(lumaArea), pu.cs->picture->getRecoBuf(areaCb), pu.cs->picture->getRecoBuf(areaCr), lumaArea, areaCb, areaCr, *pu.cu, pu, m_pcInterPred);
      int chromaIdx = -1;
#if DIMD
      if (pu.cs->slice->getSPS()->getUseDimd())
      {
        chromaIdx = pu.intraDir[ChannelType::CHROMA] == DM_CHROMA_IDX ? 0 : (pu.intraDir[ChannelType::CHROMA] == DIMD_CHROMA_IDX ? 1 : pu.candId + 2);
      }
      else
      {
#endif
        chromaIdx = pu.intraDir[ChannelType::CHROMA] == DM_CHROMA_IDX ? 0 : pu.candId + 1;
#if DIMD
      }
#endif
      pu.intraDir[ChannelType::CHROMA] = pu.cu->chromaList[chromaIdx];
      CHECK(pu.intraDir[ChannelType::CHROMA] < 0, "wrong intraDir in chroma reordering");
  }
  if (pu.parseChromaMode && compID == COMPONENT_Cb && (!pu.cs->sps->getUseChromaReordering() || !CS::isDualITree(*pu.cs) || !pu.cs->slice->isIntra()))
  {
    unsigned chromaCandModes[NUM_CHROMA_MODE];
    PU::getIntraChromaCandModes(pu, chromaCandModes);

    CHECK(pu.candId >= NUM_CHROMA_MODE, "Chroma prediction mode index out of bounds");
    CHECK(PU::isLMCMode(chromaCandModes[pu.candId]), "The intra dir cannot be LM_CHROMA for this path");
    CHECK(chromaCandModes[pu.candId] == DM_CHROMA_IDX, "The intra dir cannot be DM_CHROMA for this path");

    pu.intraDir[ChannelType::CHROMA] = chromaCandModes[pu.candId];
  }
#endif

  const uint32_t chFinalMode = PU::getFinalIntraMode(pu, chType);
  PelBuf         pReco       = cs.getRecoBuf(area);

  //===== init availability pattern =====
  CompArea areaPredReg(COMPONENT_Y, tu.chromaFormat, area);
#if SIGN_PREDICTION
  if (!isJCCR || compID != COMPONENT_Cr)
  {
#endif
  bool isInitPatternUnused = false;
#if INTRA_CHROMA_CCCM
  isInitPatternUnused |= isChroma(compID) && pu.cccmFlag;
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
  isInitPatternUnused |= chFinalMode == PNN_IDX && !IntraPredictionNN::isUpsamplingNeeded(area);
#endif
  if (!isInitPatternUnused)
  {
    m_pcIntraPred->initIntraPatternChType(*tu.cu, area);
  }

  //===== get prediction signal =====
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION	  
  if (compID != COMPONENT_Y && pu.decoderDerivedCcpMode)
  {
    if (compID == COMPONENT_Cb)
    {
      m_pcIntraPred->xGetLumaRecPixels(pu, area);
      pu.cccmFlag = 1;
      m_pcIntraPred->xGetLumaRecPixels(pu, area);
      std::vector<DecoderDerivedCcpCandidate> decoderDerivedCcpList;
      m_pcIntraPred->decoderDerivedCcp(pu, decoderDerivedCcpList);

      pu.intraDir[ChannelType::CHROMA] = decoderDerivedCcpList[0].lmIndex;
      pu.cccmFlag = decoderDerivedCcpList[0].isCccm;
      pu.lbccpFlag = decoderDerivedCcpList[0].isLbccp;
      pu.curCand = decoderDerivedCcpList[0].ddccpCand;

      PelBuf predCr = cs.getPredBuf(tu.blocks[COMPONENT_Cr]);
      if (pu.cccmFlag)
      {
        m_pcIntraPred->predIntraCCCM(pu, piPred, predCr, pu.intraDir[ChannelType::CHROMA]);
      }
      else
      {
        m_pcIntraPred->predIntraChromaLM( compID, piPred, pu, area, pu.intraDir[ChannelType::CHROMA] );
        m_pcIntraPred->initIntraPatternChType(*tu.cu, pu.Cr());
        m_pcIntraPred->xGetLumaRecPixels(pu, pu.Cr());
        m_pcIntraPred->predIntraChromaLM(COMPONENT_Cr, predCr, pu, tu.Cr(), pu.intraDir[ChannelType::CHROMA]);
      }
      m_pcIntraPred->predDecoderDerivedIntraCCCMFusions(pu, piPred, predCr, decoderDerivedCcpList);
      pu.cccmFlag = 0;
      pu.lbccpFlag = 0;
      pu.curCand = decoderDerivedCcpList[0].ddccpCand;
    }
  }
  else
#endif
#if JVET_AD0188_CCP_MERGE
  if (compID != COMPONENT_Y && pu.idxIntraCcpMerge)
  {
    if (compID == COMPONENT_Cb)
    {
      PelBuf            predCr = cs.getPredBuf(tu.blocks[COMPONENT_Cr]);
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
      CcpModelCandidate candList[MAX_CCP_CAND_LIST_INIT_SIZE];
      static CcpModelCandidate cand[MAX_NUM_DERIVED_CCP_ADJUST_CAND];
      int candFlyNum = 0;
      int candNum = PU::getIntraCcpCandidateList( pu, candList, -1, &cand[0], candFlyNum );

      if( pu.ccpMergeAdjustFlag && candNum < MAX_CCP_CAND_LIST_INIT_SIZE )
      {
        m_pcIntraPred->deriveCcpMergeAdjustCands( pu, pu.blocks[1], &cand[0], candFlyNum );

        for( int i = 0; i < candFlyNum; i++ )
        {
          candList[candNum] = cand[i];
          candNum++;
          if( candNum >= MAX_CCP_CAND_LIST_INIT_SIZE )
          {
            break;
          }
        }
      }
#else
      CcpModelCandidate candList[MAX_CCP_CAND_LIST_SIZE];
      const int candNum = PU::getIntraCcpCandidateList(pu, candList);
#endif

      int candIdx            = pu.idxIntraCcpMerge - 1;
      bool hasFilteredCCCM   = false;
      bool hasFilteredCCLM   = false;
      bool hasFilteredNSCCCM = false;
      bool hasFilteredGLM[8] = { false, false, false, false, false, false, false, false};
      bool hasFilteredMFCCCM = false;

      for (int i = 0; i < candNum; i++)
      {
        if (candList[i].type & CCP_TYPE_CCCM)
        {
          if (!hasFilteredCCCM)
          {
            m_pcIntraPred->xCccmCreateLumaRef(pu, area);
            hasFilteredCCCM = true;
          }
        }
        else if (candList[i].type & CCP_TYPE_MDFCCCM)
        {
          if (!hasFilteredMFCCCM)
          {
            if (!hasFilteredCCCM)
            {
              pu.cccmMultiFilterIdx = 0;
              m_pcIntraPred->xCccmCreateLumaRef(pu, area);
              hasFilteredCCCM = true;
            }
            pu.cccmMultiFilterIdx = 1;
            m_pcIntraPred->xCccmCreateLumaRef(pu, area);
            pu.cccmMultiFilterIdx = 2;
            m_pcIntraPred->xCccmCreateLumaRef(pu, area);
            pu.cccmMultiFilterIdx = 3;
            m_pcIntraPred->xCccmCreateLumaRef(pu, area);
            pu.cccmMultiFilterIdx = 0;
            hasFilteredMFCCCM = true;
          }
        }
        else if (candList[i].type & CCP_TYPE_NSCCCM
          )
        {
          if (!hasFilteredNSCCCM)
          {
            pu.cccmNoSubFlag = 1;
            m_pcIntraPred->xCccmCreateLumaNoSubRef(pu, area);
            pu.cccmNoSubFlag = 0;
            hasFilteredNSCCCM  = true;
          }
        }
        else if (candList[i].type & CCP_TYPE_CCLM)
        {
          if (!hasFilteredCCLM)
          {
            m_pcIntraPred->xGetLumaRecPixels(pu, area);
            hasFilteredCCLM = true;
          }
        }
        else if (candList[i].type & (CCP_TYPE_GLM0123 | CCP_TYPE_GLM4567))
        {
          int filtertype = candList[i].glmIdc - 1;
          if (!hasFilteredGLM[filtertype])
          {
            pu.glmIdc = filtertype + 1;
            m_pcIntraPred->xGetLumaRecPixels(pu, area);
            pu.glmIdc = 0;
            hasFilteredGLM[filtertype] = true;
          }
        }
        else
        {
          THROW("Invalid type");
        }
      }
      CHECK(pu.idxIntraCcpMerge < 1 || pu.idxIntraCcpMerge > MAX_CCP_CAND_LIST_SIZE, " Invalid idxIntraCcpMerge index");

#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
#if JVET_AL0126_CCP_MERGE_WITH_ADJUST
      int fusionList[ MAX_CCP_CAND_LIST_INIT_SIZE * 2 ] = { MAX_CCP_CAND_LIST_INIT_SIZE };

      if( pu.ccpMergeAdjustFlag )
      {
        int fusionList2[ MAX_CCP_CAND_LIST_INIT_SIZE * 2 ] = { MAX_CCP_CAND_LIST_INIT_SIZE };
        m_pcIntraPred->reorderCcpCandidates( pu, candList, candNum, fusionList2 );
        candNum = std::min( candNum, pu.cs->sps->getMaxNumCcpMergeAdjustCand() );

        if( pu.ccpMergeAdjustFlag == 2 )
        {
          pu.ccpMergeAdjustFlag = 1;
          m_pcIntraPred->adjustCcpCandidates( pu, candList, candNum, candIdx );
          pu.ccpMergeAdjustFlag = 2;
          m_pcIntraPred->adjustCcpCandidates( pu, candList, candNum, candIdx );
        }
        else
        {
          m_pcIntraPred->adjustCcpCandidates( pu, candList, candNum, candIdx );
        }
      }
      else
#else
      int fusionList[MAX_DDCCP_FUSION_NUM * 2] = { MAX_DDCCP_FUSION_NUM };
#endif
      m_pcIntraPred->reorderCcpCandidates(pu, candList, candNum, fusionList);
#else
      m_pcIntraPred->reorderCcpCandidates(pu, candList, candNum);
#endif
      pu.curCand = candList[candIdx];
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION
      if (pu.decoderDerivedNonLocalCCPFusion > 0)
      {
        int Idx = 2 * (pu.decoderDerivedNonLocalCCPFusion - 1);
        m_pcIntraPred->predDecoderDerivedCcpMergeFusion(pu, piPred, predCr, candList[fusionList[Idx]], candList[fusionList[Idx + 1]]);
      }
      else
#endif
      m_pcIntraPred->predCcpCandidate(pu, piPred, predCr);
    }
  }
  else
#endif
#if INTRA_CHROMA_CCCM
  if( compID != COMPONENT_Y && pu.cccmFlag )
  {
    // Create both Cb and Cr predictions when here for Cb
    if( compID == COMPONENT_Cb )
    {
      const PredictionUnit& pu = *tu.cu->firstPU;
      PelBuf predCr            = cs.getPredBuf( tu.blocks[COMPONENT_Cr] );

      m_pcIntraPred->xGetLumaRecPixels( pu, area );
      m_pcIntraPred->predIntraCCCM( pu, piPred, predCr, chFinalMode );
    }
  }
  else
#endif
  if (compID != COMPONENT_Y && PU::isLMCMode(chFinalMode))
  {
#if JVET_AK0064_CCP_LFNST_NSPT
    if (compID == COMPONENT_Cb)
    {
#endif
      const PredictionUnit& pu = *tu.cu->firstPU;
      m_pcIntraPred->xGetLumaRecPixels( pu, area );
      m_pcIntraPred->predIntraChromaLM( compID, piPred, pu, area, chFinalMode );
#if JVET_AK0064_CCP_LFNST_NSPT
      CompArea areaCr = pu.Cr();
      m_pcIntraPred->initIntraPatternChType(*tu.cu, areaCr);
      PelBuf predCr = cs.getPredBuf(tu.blocks[COMPONENT_Cr]);
      m_pcIntraPred->xGetLumaRecPixels(pu, areaCr);
      m_pcIntraPred->predIntraChromaLM(COMPONENT_Cr, predCr, pu, areaCr, chFinalMode);
    }
#endif
  }
  else
  {
#if INTRA_TMP
    if (PU::isTmp(pu, chType))
    {
      int foundCandiNum;
      RefTemplateType tempType = m_pcIntraPred->getRefTemplateType(*(tu.cu), tu.cu->blocks[COMPONENT_Y]);

      if( tempType != RefTemplateType::NO_TEMPLATE )
      {
        m_pcIntraPred->getTargetTemplate(tu.cu, pu.lwidth(), pu.lheight(), tempType);

        m_pcIntraPred->candidateSearchIntra(tu.cu, pu.lwidth(), pu.lheight(), tempType
#if JVET_AG0136_INTRA_TMP_LIC || (JVET_AG0146_DIMD_ITMP_IBC || JVET_AG0152_SGPM_ITMP_IBC || JVET_AG0151_INTRA_TMP_MERGE_MODE)
                                            , false
#endif
        );
#if JVET_AH0200_INTRA_TMP_BV_REORDER
        if (!tu.cu->tmpFlmFlag && !tu.cu->tmpFusionFlag)
        {
          if (pu.lwidth() * pu.lheight() > TMP_SKIP_REFINE_THRESHOLD)
          {
            tu.cu->tmpIsSubPel = 0;
            tu.cu->tmpSubPelIdx = 0;
          }
          else
          {
#if JVET_AI0129_INTRA_TMP_OVERLAPPING_REFINEMENT
            m_pcIntraPred->searchFracCandidate(tu.cu, m_pcIntraPred->getTargetPatch(), tempType);
#else
            m_pcIntraPred->searchFracCandidate(tu.cu, m_pcIntraPred->getTargetPatch(floorLog2(std::max(pu.lwidth(), pu.lheight())) - 2), tempType);
#endif
          }
        }
#endif

#if JVET_AG0136_INTRA_TMP_LIC
        if (tu.cu->tmpLicFlag)
        {
          PelBuf bufDumb;
          if ((tu.cu)->tmpFusionFlag)
          {
            IntraTMPFusionInfo infoIntermediate[TMP_GROUP_IDX << 1] = {
              { true, false, 0, TMP_FUSION_NUM },
              { true, false, TMP_FUSION_NUM, TMP_FUSION_NUM },
              { true, false, TMP_FUSION_NUM << 1, TMP_FUSION_NUM },
              { true, true, 0, TMP_FUSION_NUM },
              { true, true, TMP_FUSION_NUM, TMP_FUSION_NUM },
              { true, true, TMP_FUSION_NUM << 1, TMP_FUSION_NUM }
            };
            infoIntermediate[(tu.cu)->tmpIdx].tmpFusionNumber = m_pcIntraPred->xCalTMPFusionNumber(infoIntermediate[(tu.cu)->tmpIdx].tmpMaxNum, 0, true);
            for (int i = 0; i < infoIntermediate[(tu.cu)->tmpIdx].tmpFusionNumber; i++)
            {
              m_pcIntraPred->setBvMvFromMemory(*(tu.cu), i + infoIntermediate[(tu.cu)->tmpIdx].tmpFusionIdx, true);
              m_pcInterPred->LicItmp(pu, bufDumb, false);
              m_pcIntraPred->getMemLicParams(
        0
                , i + infoIntermediate[(tu.cu)->tmpIdx].tmpFusionIdx) = m_pcInterPred->getArrayLicParams();
            }
          }
          else
          {
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
            m_pcIntraPred->setBvMvFromMemory(*(tu.cu), (tu.cu)->tmpIdx, true);
            m_pcInterPred->LicItmp(pu, bufDumb, false);
            m_pcIntraPred->getMemLicParams(
        0
              , (tu.cu)->tmpIdx) = m_pcInterPred->getArrayLicParams();
#endif
          }
        }
#endif
#if JVET_AD0086_ENHANCED_INTRA_TMP
#if !REMOVE_INTRATMP_FLM
        if (tu.cu->tmpFlmFlag)
        {
          m_pcIntraPred->xCalTmpFlmParam(tu.cu, pu.lwidth(), pu.lheight(), tempType);
        }
#endif
        if (tu.cu->tmpFusionFlag)
        {//CHECK(1,"ERROR")
          m_pcIntraPred->xTMPBuildFusionCandidate(*tu.cu, tempType
#if JVET_AG0136_INTRA_TMP_LIC
                                                  , (tu.cu)->tmpLicFlag
#endif
          );
        }
#if !JVET_AH0200_INTRA_TMP_BV_REORDER
        if (pu.cu->tmpIsSubPel)
        {
          m_pcIntraPred->xPadForInterpolation(pu.cu);
        }
#endif
        m_pcIntraPred->generateTMPrediction( piPred.buf, piPred.stride, foundCandiNum, pu
#if JVET_AG0136_INTRA_TMP_LIC
                                            , (tu.cu)->tmpLicFlag
                                            , !(tu.cu)->tmpFlmFlag
#endif
        );
#else
        m_pcIntraPred->generateTMPrediction( piPred.buf, piPred.stride, pu.Y(), foundCandiNum, pu.cu );
#endif

#if JVET_AD0086_ENHANCED_INTRA_TMP
#if JVET_AG0136_INTRA_TMP_LIC
        if ((tu.cu)->tmpLicFlag)
        {
          if (!(tu.cu)->tmpFusionFlag)
          {
#if JVET_AH0200_INTRA_TMP_BV_REORDER
            PelBuf bufDumb;
            m_pcInterPred->LicItmp(pu, bufDumb, false);
            const auto& arrayLicParams = m_pcInterPred->getArrayLicParams();
#else
            const auto& arrayLicParams = m_pcIntraPred->getMemLicParams(
        0
              , (tu.cu)->tmpIdx);
#endif
              piPred.linearTransform(arrayLicParams[1], arrayLicParams[0], arrayLicParams[2], true, (tu.cu)->cs->slice->clpRng(COMPONENT_Y));
          }
        }
#endif
        m_pcIntraPred->xGenerateTmpFlmPred(piPred, pu.lwidth(), pu.lheight(), tempType, tu.cu);
        m_pcIntraPred->xTMPFusionApplyModel(piPred, pu.lwidth(), pu.lheight(), tempType, tu.cu
#if JVET_AG0136_INTRA_TMP_LIC
                                            , (tu.cu)->tmpLicFlag
#endif
        );
#endif
      }
      else
      {
        foundCandiNum = 1;
#if JVET_AC0115_INTRA_TMP_DIMD_MTS_LFNST 
        m_pcIntraPred->generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (tu.cu->cs->sps->getBitDepth(ChannelType::LUMA) - 1), pu.cu);
#else
        m_pcIntraPred->generateTmDcPrediction(piPred.buf, piPred.stride, pu.lwidth(), pu.lheight(), 1 << (tu.cu->cs->sps->getBitDepth(ChannelType::LUMA) - 1));
#endif

        pu.interDir               = 1;             // use list 0 for IBC mode
        pu.refIdx[REF_PIC_LIST_0] = IBC_REF_IDX;   // last idx in the list
        pu.mv->set(0, 0);
        pu.bv.set(0, 0);
      }
#if INTRA_OBMC
      PU::spanMotionInfo(pu);
      if (pu.cu->obmcFlag)
      {
        pu.cu->isobmcMC = true;
        m_pcInterPred->subBlockOBMC(pu, nullptr, true, false);
        pu.cu->isobmcMC = false;
      }
      pu.cu->intraTmpDimdMode = m_pcIntraPred->deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
        , pu.cu->dimdDerivedIntraDir2nd
#endif
      );
#endif
      assert(foundCandiNum >= 1);
    }
    else if (PU::isMIP(pu, chType))
#else
    if( PU::isMIP( pu, chType ) )
#endif
    {
      m_pcIntraPred->initIntraPatternChType(*tu.cu, area, false
#if SGPM
        , 0
#endif
#if JVET_AB0157_INTRA_FUSION
        , true
#endif
#if JVET_AJ0249_NEURAL_NETWORK_BASED
        , false, true
#endif
      );
      m_pcIntraPred->initIntraMip( pu, area );
      m_pcIntraPred->predIntraMip( compID, piPred, pu );
#if MIP_DIMD_LFNST
      if (pu.cu->lfnstIdx > 0
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
        || tu.cs->sps->getImplicitMtsIntraEnabled()
#endif
        )
      {
        pu.cu->mipDimdMode = m_pcIntraPred->deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
          , pu.cu->dimdDerivedIntraDir2nd
#endif
        );
      }
#endif
    }
#if EIP
    else if (PU::isEIP(pu, chType))
    {
      const bool isEncoder = pu.cs->pcv->isEncoder;
      m_pcIntraPred->initEipParams(pu, COMPONENT_Y);
      if (!isEncoder)
      {
        if (pu.cu->eipMerge)
        {
          static_vector<EipModelCandidate, MAX_MERGE_EIP> eipMergeCandList;
          m_pcIntraPred->getNeiEipCands(pu, eipMergeCandList);
          m_pcIntraPred->reorderEipCands(pu, eipMergeCandList);
          pu.cu->eipModel = eipMergeCandList[pu.intraDir[ChannelType::LUMA]];
        }
        else
        {
          static_vector<EipModelCandidate, NUM_DERIVED_EIP> eipModelCandList;
          m_pcIntraPred->getCurEipCands(pu, eipModelCandList);
          pu.cu->eipModel = eipModelCandList[0];
        }
      }
      m_pcIntraPred->eipPred(pu, piPred);
      if (!isEncoder)
      {
        pu.cu->eipModel.eipDimdMode = IntraPrediction::deriveIpmForTransform(*pu.cu, piPred
#if DERIVE_2ND_VIPM
          , pu.cu->eipModel.eipDimdMode2nd
#endif
        );
#if JVET_AI0050_INTER_MTSS
        pu.cu->dimdDerivedIntraDir2nd = pu.cu->eipModel.eipDimdMode2nd;
#endif
      }
    }
#endif
    else
    {
      m_pcIntraPred->predIntraAng(compID, piPred, pu);
#if DIMD
      if (compID != COMPONENT_Y && pu.isChromaFusion)
      {
        m_pcIntraPred->geneChromaFusionPred(compID, piPred, pu);
      }
#endif
    }
  }
#if JVET_AK0222_SGPM_DIMD_LFNST
    if (compID == COMPONENT_Y && pu.cu->sgpmFlag && tu.cu->lfnstIdx && pu.cu->lwidth() * pu.cu->lheight() < MAX_SGPM_VIPM_SIZE)
    {
      pu.cu->dimdDerivedIntraDir = m_pcIntraPred->deriveIpmForTransform(*pu.cu, piPred, pu.cu->dimdDerivedIntraDir2nd);
    }
#endif
#if JVET_AK0064_CCP_LFNST_NSPT
  if (compID != COMPONENT_Y)
  {
    if (compID == COMPONENT_Cb && PU::isLMCMode(chFinalMode) && tu.cu->lfnstIdx)
    {
      PelBuf predCr = cs.getPredBuf(tu.blocks[COMPONENT_Cr]);
      IntraPrediction::deriveChromaIpmForTransform(piPred, predCr, *pu.cu);
    }
  }
#endif
#if SIGN_PREDICTION
  if (isJCCR && compID == COMPONENT_Cb
#if JVET_AK0064_CCP_LFNST_NSPT
      && !PU::isLMCMode(chFinalMode)
#endif
#if INTRA_CHROMA_CCCM
      && !pu.cccmFlag
#endif
#if JVET_AD0188_CCP_MERGE
     && !pu.idxIntraCcpMerge
#endif
#if JVET_AG0154_DECODER_DERIVED_CCP_FUSION	  
    && !pu.decoderDerivedCcpMode
#endif
  ) // Cr prediction was done already for CCCM
  {
    PelBuf piPredCr = cs.getPredBuf(tu.blocks[COMPONENT_Cr]);
    m_pcIntraPred->initIntraPatternChType(*tu.cu, areaCr);
    if( PU::isLMCMode( chFinalMode ) )
    {
      const PredictionUnit& pu = *tu.cu->firstPU;
      m_pcIntraPred->xGetLumaRecPixels( pu, areaCr );
      m_pcIntraPred->predIntraChromaLM( COMPONENT_Cr, piPredCr, pu, areaCr, chFinalMode );
    }
    else if( PU::isMIP( pu, chType ) )
    {
      m_pcIntraPred->initIntraMip( pu, area );
      m_pcIntraPred->predIntraMip( COMPONENT_Cr, piPredCr, pu );
    }
    else
    {
      m_pcIntraPred->predIntraAng( COMPONENT_Cr, piPredCr, pu );
#if DIMD
      if (pu.isChromaFusion)
      {
        m_pcIntraPred->geneChromaFusionPred( COMPONENT_Cr, piPredCr, pu );
      }
#endif
    }
  }
  }
#endif
  const Slice           &slice = *cs.slice;
  bool flag = slice.getLmcsEnabledFlag() && (slice.isIntra() || (!slice.isIntra() && m_pcReshape->getCTUFlag()));
  if (flag && slice.getPicHeader()->getLmcsChromaResidualScaleFlag() && (compID != COMPONENT_Y) && (tu.cbf[COMPONENT_Cb] || tu.cbf[COMPONENT_Cr]))
  {
#if LMCS_CHROMA_CALC_CU
    const Area      area  = tu.cu->Y().valid()
                              ? tu.cu->Y()
                              : Area(recalcPosition(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.cu->block(tu.chType).pos()),
                                     recalcSize(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.cu->block(tu.chType).size()));
#else
    const Area      area  = tu.Y().valid()
                              ? tu.Y()
                              : Area(recalcPosition(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.block(tu.chType).pos()),
                                     recalcSize(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.block(tu.chType).size()));
#endif
    const CompArea &areaY = CompArea(COMPONENT_Y, tu.chromaFormat, area);
    int adj = m_pcReshape->calculateChromaAdjVpduNei(tu, areaY);
    tu.setChromaAdj(adj);
  }
  //===== inverse transform =====
  PelBuf piResi = cs.getResiBuf( area );
  flag          = flag && (tu.blocks[compID].width * tu.blocks[compID].height > 4);

  const QpParam cQP( tu, compID );
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
  if (chType == ChannelType::LUMA && !tu.cu->lfnstIdx && tu.mtsIdx[0] == MtsType::DCT2_DCT2 && tu.cs->sps->getImplicitMtsIntraEnabled())
  {
#if JVET_AK0217_INTRA_MTSS
    bool secondGroup = false;
    tu.intraDirStat = TU::getFinalIntraModeForTransform(tu, COMPONENT_Y, secondGroup);
#else
    tu.intraDirStat = TU::getFinalIntraModeForTransform(tu, COMPONENT_Y);
#endif
  }
#endif
#if SIGN_PREDICTION
  bool bJccrWithCr = tu.jointCbCr && !(tu.jointCbCr >> 1);
  bool bIsJccr     = tu.jointCbCr && isChroma(compID);
  ComponentID signPredCompID = bIsJccr ? (bJccrWithCr ? COMPONENT_Cr : COMPONENT_Cb): compID;
  bool reshapeChroma = flag && TU::getCbf(tu, signPredCompID) && isChroma(signPredCompID) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag();
  m_pcTrQuant->predCoeffSigns(tu, compID, reshapeChroma);
#endif
  if( tu.jointCbCr && isChroma(compID) )
  {
    if( compID == COMPONENT_Cb )
    {
      PelBuf resiCr = cs.getResiBuf( tu.blocks[ COMPONENT_Cr ] );
      if( tu.jointCbCr >> 1 )
      {
        m_pcTrQuant->invTransformNxN( tu, COMPONENT_Cb, piResi, cQP );
      }
      else
      {
        const QpParam qpCr( tu, COMPONENT_Cr );
        m_pcTrQuant->invTransformNxN( tu, COMPONENT_Cr, resiCr, qpCr );
      }
      m_pcTrQuant->invTransformICT( tu, piResi, resiCr );
    }
  }
  else if (TU::getCbf(tu, compID))
  {
    m_pcTrQuant->invTransformNxN( tu, compID, piResi, cQP );
  }
  else
  {
    piResi.fill( 0 );
  }

  //===== reconstruction =====
  if (flag && (TU::getCbf(tu, compID) || tu.jointCbCr) && isChroma(compID) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag())
  {
    piResi.scaleSignal(tu.getChromaAdj(), 0, tu.cu->cs->slice->clpRng(compID));
  }
  {
    cs.setDecomp( area );
  }

#if REUSE_CU_RESULTS
  CompArea    tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
  PelBuf tmpPred;
#endif
  if (slice.getLmcsEnabledFlag() && (m_pcReshape->getCTUFlag() || slice.isIntra()) && compID == COMPONENT_Y)
  {
#if REUSE_CU_RESULTS
    tmpPred = m_tmpStorageCtu->getBuf(tmpArea);
    tmpPred.copyFrom(piPred);
#endif
  }
#if JVET_AG0145_ADAPTIVE_CLIPPING
  ClpRng clpRng = tu.cu->cs->slice->clpRng(compID);
  if (compID == COMPONENT_Y)
  {
    if (pu.cu->cs->sps->getUseLmcs() && pu.cu->cs->picHeader->getLmcsEnabledFlag())
    {
      std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
      clpRng.min = fwdLUT[cs.slice->getLumaPelMin()];
      clpRng.max = fwdLUT[cs.slice->getLumaPelMax()];
    }
    else
    {
      clpRng.min = cs.slice->getLumaPelMin();
      clpRng.max = cs.slice->getLumaPelMax();
    }
  }
#if NNVC_USE_PRED
  piPredCustom.copyFrom( piPred );
#endif
#if KEEP_PRED_AND_RESI_SIGNALS || NNVC_USE_PRED
  pReco.reconstruct( piPred, piResi, clpRng );
#else
  piPred.reconstruct(piPred, piResi, clpRng);
  pReco.copyFrom( piPred );
#if NN_LF_UNIFIED
  piPred.copyFrom(piPredCustom);
#endif
#endif
#else //Adaptive Clipping
#if KEEP_PRED_AND_RESI_SIGNALS || NNVC_USE_PRED
  pReco.reconstruct( piPred, piResi, tu.cu->cs->slice->clpRng( compID ) );
#else
  piPred.reconstruct(piPred, piResi, tu.cu->cs->slice->clpRng(compID));
  pReco.copyFrom( piPred );
#if NN_LF_UNIFIED
  piPred.copyFrom(piPredCustom);
#endif  
#endif
#endif //Adaptive Clipping
  if (slice.getLmcsEnabledFlag() && (m_pcReshape->getCTUFlag() || slice.isIntra()) && compID == COMPONENT_Y)
  {
#if REUSE_CU_RESULTS
    piPred.copyFrom(tmpPred);
#endif
  }
#if REUSE_CU_RESULTS || SIGN_PREDICTION
#if !SIGN_PREDICTION
  if( cs.pcv->isEncoder )
#endif
  {
    cs.picture->getRecoBuf(area).copyFrom(pReco);
    cs.picture->getPredBuf(area).copyFrom(piPred);
#if NNVC_USE_PRED
    if (cs.pcv->isEncoder)
    {
      piPredCustom.copyFrom(piPred);
    }
#endif  
  }
#endif
}

void DecCu::xIntraRecACTBlk(TransformUnit& tu)
{
  CodingStructure      &cs = *tu.cs;
  const PredictionUnit &pu    = *tu.cs->getPU(tu.blocks[COMPONENT_Y], ChannelType::LUMA);
  const Slice          &slice = *cs.slice;

  CHECK(!tu.Y().valid() || !tu.Cb().valid() || !tu.Cr().valid(), "Invalid TU");
  CHECK(&pu != tu.cu->firstPU, "wrong PU fetch");
  CHECK(pu.intraDir[ChannelType::CHROMA] != DM_CHROMA_IDX, "chroma should use DM mode for adaptive color transform");

  bool flag = slice.getLmcsEnabledFlag() && (slice.isIntra() || (!slice.isIntra() && m_pcReshape->getCTUFlag()));
  if (flag && slice.getPicHeader()->getLmcsChromaResidualScaleFlag())
  {
#if LMCS_CHROMA_CALC_CU
    const Area      area  = tu.cu->Y().valid()
                              ? tu.cu->Y()
                              : Area(recalcPosition(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.cu->block(tu.chType).pos()),
                                     recalcSize(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.cu->block(tu.chType).size()));
#else
    const Area      area  = tu.Y().valid()
                              ? tu.Y()
                              : Area(recalcPosition(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.block(tu.chType).pos()),
                                     recalcSize(tu.chromaFormat, tu.chType, ChannelType::LUMA, tu.block(tu.chType).size()));
#endif
    const CompArea &areaY = CompArea(COMPONENT_Y, tu.chromaFormat, area);
    int            adj = m_pcReshape->calculateChromaAdjVpduNei(tu, areaY);
    tu.setChromaAdj(adj);
  }

  for (int i = 0; i < getNumberValidComponents(tu.chromaFormat); i++)
  {
    ComponentID          compID = (ComponentID)i;
    const CompArea       &area = tu.blocks[compID];
    const ChannelType    chType = toChannelType(compID);

    PelBuf piPred = cs.getPredBuf(area);
    m_pcIntraPred->initIntraPatternChType(*tu.cu, area);
    if (PU::isMIP(pu, chType))
    {
      m_pcIntraPred->initIntraMip(pu, area);
      m_pcIntraPred->predIntraMip(compID, piPred, pu);
#if MIP_DIMD_LFNST
      if (pu.cu->lfnstIdx > 0
#if JVET_AK0187_IMPLICIT_MTS_LUT_EXTENSION
        || tu.cs->sps->getImplicitMtsIntraEnabled()
#endif
        )
      {
        pu.cu->mipDimdMode = m_pcIntraPred->deriveIpmForTransform(*pu.cu, piPred
#if JVET_AK0217_INTRA_MTSS || JVET_AI0050_INTER_MTSS
          , pu.cu->dimdDerivedIntraDir2nd 
#endif
        );
      }
#endif
    }
    else
    {
      m_pcIntraPred->predIntraAng(compID, piPred, pu);
    }

    PelBuf piResi = cs.getResiBuf(area);

    QpParam cQP(tu, compID);

    if (tu.jointCbCr && isChroma(compID))
    {
      if (compID == COMPONENT_Cb)
      {
        PelBuf resiCr = cs.getResiBuf(tu.blocks[COMPONENT_Cr]);
        if (tu.jointCbCr >> 1)
        {
          m_pcTrQuant->invTransformNxN(tu, COMPONENT_Cb, piResi, cQP);
        }
        else
        {
          QpParam qpCr(tu, COMPONENT_Cr);

          m_pcTrQuant->invTransformNxN(tu, COMPONENT_Cr, resiCr, qpCr);
        }
        m_pcTrQuant->invTransformICT(tu, piResi, resiCr);
      }
    }
    else
    {
      if (TU::getCbf(tu, compID))
      {
        m_pcTrQuant->invTransformNxN(tu, compID, piResi, cQP);
      }
      else
      {
        piResi.fill(0);
      }
    }

    cs.setDecomp(area);
  }

  cs.getResiBuf(tu).colorSpaceConvert(cs.getResiBuf(tu), false, tu.cu->cs->slice->clpRng(COMPONENT_Y));

  for (int i = 0; i < getNumberValidComponents(tu.chromaFormat); i++)
  {
    ComponentID          compID = (ComponentID)i;
    const CompArea       &area = tu.blocks[compID];

    PelBuf piPred = cs.getPredBuf(area);
    PelBuf piResi = cs.getResiBuf(area);
    PelBuf piReco = cs.getRecoBuf(area);
#if NNVC_USE_PRED
    PelBuf piPredCustom = cs.getPredBufCustom(area);
#endif
    PelBuf tmpPred;
    if (slice.getLmcsEnabledFlag() && (m_pcReshape->getCTUFlag() || slice.isIntra()) && compID == COMPONENT_Y)
    {
      CompArea tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
      tmpPred = m_tmpStorageCtu->getBuf(tmpArea);
      tmpPred.copyFrom(piPred);
    }

    if (flag && isChroma(compID) && (tu.blocks[compID].width*tu.blocks[compID].height > 4) && slice.getPicHeader()->getLmcsChromaResidualScaleFlag())
    {
      piResi.scaleSignal(tu.getChromaAdj(), 0, tu.cu->cs->slice->clpRng(compID));
    }
#if NNVC_USE_PRED
    piPredCustom.copyFrom(piPred);
#endif
    piPred.reconstruct(piPred, piResi, tu.cu->cs->slice->clpRng(compID));
    piReco.copyFrom(piPred);
#if NN_LF_UNIFIED
    piPred.copyFrom(piPredCustom);
#endif
    if (slice.getLmcsEnabledFlag() && (m_pcReshape->getCTUFlag() || slice.isIntra()) && compID == COMPONENT_Y)
    {
      piPred.copyFrom(tmpPred);
    }

    if (cs.pcv->isEncoder)
    {
      cs.picture->getRecoBuf(area).copyFrom(piReco);
      cs.picture->getPredBuf(area).copyFrom(piPred);
#if NNVC_USE_PRED 
      if (cs.pcv->isEncoder)
      {
        piPredCustom.copyFrom(piPred);
      }
#endif    
    }
  }
}

void DecCu::xReconIntraQT( CodingUnit &cu )
{
  if (CU::isPLT(cu))
  {
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (CS::isDualITree(*cu.cs))
#else
    if (cu.isSepTree())
#endif
    {
      if (isLuma(cu.chType))
      {
        xReconPLT(cu, COMPONENT_Y, 1);
      }
      if (isChromaEnabled(cu.chromaFormat) && cu.chType == ChannelType::CHROMA)
      {
        xReconPLT(cu, COMPONENT_Cb, 2);
      }
    }
    else
    {
      xReconPLT(cu, COMPONENT_Y, getNumberValidComponents(cu.chromaFormat));
    }
#if ENABLE_OBMC
    if (cu.chType == ChannelType::LUMA)
    {
      PU::spanSCCInfo(*cu.firstPU);
    }
#endif
    return;
  }

  if (cu.colorTransform)
  {
    xIntraRecACTQT(cu);
  }
  else
  {
    for (auto chType = ChannelType::LUMA; chType <= ::getLastChannel(cu.chromaFormat); chType++)
    {
      if (cu.block(chType).valid())
      {
        xIntraRecQT(cu, chType);
      }
    }
  }
#if INTRA_TMP
  if (cu.blocks[to_underlying(ChannelType::LUMA)].valid() && cu.tmpFlag)
  {
    PU::spanMotionInfo(*cu.firstPU);
  }
#endif
#if ENABLE_OBMC
  if (cu.chType == ChannelType::LUMA)
  {
    PU::spanSCCInfo(*cu.firstPU);
  }
#endif
}

void DecCu::xReconPLT(CodingUnit &cu, ComponentID compBegin, uint32_t numComp)
{
  const SPS&       sps = *(cu.cs->sps);
  TransformUnit&   tu = *cu.firstTU;
  PelBuf    curPLTIdx = tu.getcurPLTIdx(compBegin);

  uint32_t height = cu.block(compBegin).height;
  uint32_t width = cu.block(compBegin).width;

  //recon. pixels
  uint32_t scaleX = getComponentScaleX(COMPONENT_Cb, sps.getChromaFormatIdc());
  uint32_t scaleY = getComponentScaleY(COMPONENT_Cb, sps.getChromaFormatIdc());
  for (uint32_t y = 0; y < height; y++)
  {
    for (uint32_t x = 0; x < width; x++)
    {
      for (uint32_t compID = compBegin; compID < (compBegin + numComp); compID++)
      {
        const int  channelBitDepth = cu.cs->sps->getBitDepth(toChannelType((ComponentID)compID));
        const CompArea &area = cu.blocks[compID];

        PelBuf       picReco   = cu.cs->getRecoBuf(area);
        PLTescapeBuf escapeValue = tu.getescapeValue((ComponentID)compID);
        if (curPLTIdx.at(x, y) == cu.curPLTSize[compBegin])
        {
          TCoeff value;
          QpParam cQP(tu, (ComponentID)compID);
          int qp = cQP.Qp(true);
          int qpRem = qp % 6;
          int qpPer = qp / 6;
          if (compBegin != COMPONENT_Y || compID == COMPONENT_Y)
          {
            int invquantiserRightShift = IQUANT_SHIFT;
            int add = 1 << (invquantiserRightShift - 1);
            value = ((((escapeValue.at(x, y)*g_invQuantScales[0][qpRem]) << qpPer) + add) >> invquantiserRightShift);
            value = ClipBD<TCoeff>(value, channelBitDepth);
            picReco.at(x, y) = Pel(value);
          }
          else if (compBegin == COMPONENT_Y && compID != COMPONENT_Y && y % (1 << scaleY) == 0 && x % (1 << scaleX) == 0)
          {
            uint32_t posYC = y >> scaleY;
            uint32_t posXC = x >> scaleX;
            int invquantiserRightShift = IQUANT_SHIFT;
            int add = 1 << (invquantiserRightShift - 1);
            value = ((((escapeValue.at(posXC, posYC)*g_invQuantScales[0][qpRem]) << qpPer) + add) >> invquantiserRightShift);
            value = ClipBD<TCoeff>(value, channelBitDepth);
            picReco.at(posXC, posYC) = Pel(value);
          }
        }
        else
        {
          uint32_t curIdx = curPLTIdx.at(x, y);
          if (compBegin != COMPONENT_Y || compID == COMPONENT_Y)
          {
            picReco.at(x, y) = cu.curPLT[compID][curIdx];
          }
          else if (compBegin == COMPONENT_Y && compID != COMPONENT_Y && y % (1 << scaleY) == 0 && x % (1 << scaleX) == 0)
          {
            uint32_t posYC = y >> scaleY;
            uint32_t posXC = x >> scaleX;
            picReco.at(posXC, posYC) = cu.curPLT[compID][curIdx];
          }
        }
      }
    }
  }
  for (uint32_t compID = compBegin; compID < (compBegin + numComp); compID++)
  {
    const CompArea &area = cu.blocks[compID];
    PelBuf picReco = cu.cs->getRecoBuf(area);
    cu.cs->picture->getRecoBuf(area).copyFrom(picReco);
#if NNVC_USE_PRED
    cu.cs->getPredBuf(cu).bufs[compID].copyFrom(picReco);
#endif    
    cu.cs->setDecomp(area);
  }
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
  cu.cs->getResiBuf(cu).bufs[0].fill(0);
#endif
#if NNVC_USE_PRED
  cu.cs->getPredBufCustom(cu).copyFrom(cu.cs->getPredBuf(cu));
#endif
}

/** Function for deriving reconstructed PU/CU chroma samples with QTree structure
* \param pcRecoYuv pointer to reconstructed sample arrays
* \param pcPredYuv pointer to prediction sample arrays
* \param pcResiYuv pointer to residue sample arrays
* \param chType    texture channel type (luma/chroma)
* \param rTu       reference to transform data
*
\ This function derives reconstructed PU/CU chroma samples with QTree recursive structure
*/

void DecCu::xIntraRecQT(CodingUnit &cu, const ChannelType chType)
{
  for( auto &currTU : CU::traverseTUs( cu ) )
  {
    if( isLuma( chType ) )
    {
      xIntraRecBlk( currTU, COMPONENT_Y );
    }
    else
    {
      const uint32_t numValidComp = getNumberValidComponents( cu.chromaFormat );

      for( uint32_t compID = COMPONENT_Cb; compID < numValidComp; compID++ )
      {
        xIntraRecBlk( currTU, ComponentID( compID ) );
      }
    }
  }
}

void DecCu::xIntraRecACTQT(CodingUnit &cu)
{
  for (auto &currTU : CU::traverseTUs(cu))
  {
    xIntraRecACTBlk(currTU);
  }
}

#include "CommonLib/dtrace_buffer.h"

void DecCu::xReconInter(CodingUnit &cu)
{
  if( cu.geoFlag )
  {
    m_pcInterPred->motionCompensationGeo( cu, m_geoMrgCtx
#if GPM_EXTENSION
                                         , m_geoAffMrgCtx
                                         , m_mvBufBDMVR
                                         , m_mvBufBDOF4GPM
                                         , m_pcIntraPred
                                         , (cu.cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag()) ? &m_pcReshape->getFwdLUT() : nullptr
#endif
                                        );
    PU::spanGeoMotionInfo(*cu.firstPU, m_geoMrgCtx,
#if GPM_EXTENSION
                           m_geoAffMrgCtx,
#endif
                           cu.firstPU->geoSplitDir,
                           cu.firstPU->geoMergeIdx
#if GPM_EXTENSION
                         , cu.firstPU->gpmDmvrRefine[0] ? m_mvBufBDOF4GPM[0] : nullptr
                         , cu.firstPU->gpmDmvrRefine[1] ? m_mvBufBDOF4GPM[1] : nullptr
#endif
    );
  }
#if JVET_AC0112_IBC_GPM
  else if (cu.firstPU->ibcGpmFlag)
  {
    m_pcInterPred->motionCompensationIbcGpm(cu, m_ibcMrgCtx, m_pcIntraPred);
#if INTRA_OBMC
    m_pcInterPred->writeLicParamToExternal(false, cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, true, cu.licScale, cu.licOffset);
#endif
  }
#endif
  else
  {
#if CIIP_EXTENSION && TIMD
    if (cu.firstPU->ciipFlag && !cu.firstPU->ciipPDPC)
    {
      PredictionUnit *pu = cu.firstPU;
      const CompArea &area = cu.Y();
      if (cu.slice->getSPS()->getUseTimd() && (cu.lwidth() * cu.lheight() <= CIIP_MAX_SIZE) && cu.cs->slice->getSPS()->getUseCiipTimd())
      {
#if SECONDARY_MPM && DIMD
        IntraPrediction::deriveDimdMode(cu.cs->picture->getRecoBuf(area), area, cu);
#endif
        cu.timdInfo.modes[0] = m_pcIntraPred->deriveTimdMode(cu.cs->picture->getRecoBuf(area), area, cu);
        pu->intraDir[ChannelType::LUMA] = MAP131TO67(cu.timdInfo.modes[0]);
      }
    }
#endif

#if JVET_AC0112_IBC_CIIP
    uint32_t savedIntraDir[2] = {cu.firstPU->intraDir[ChannelType::LUMA], cu.firstPU->intraDir[ChannelType::CHROMA]};
    if (CU::isIBC(cu) && cu.firstPU->ibcCiipFlag)
    {
      uint32_t ibcCiipIntraList[IBC_CIIP_MAX_NUM_INTRA_CANDS] = {PLANAR_IDX, HOR_IDX};
#if TIMD
#if DIMD
      m_pcIntraPred->deriveDimdMode(cu.cs->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
#endif
      cu.timdInfo.modes[0] = m_pcIntraPred->deriveTimdMode(cu.cs->picture->getRecoBuf(cu.Y()), cu.Y(), cu);
      ibcCiipIntraList[0] = MAP131TO67(cu.timdInfo.modes[0]);
      ibcCiipIntraList[1] = cu.timdInfo.isBlended ? MAP131TO67(cu.timdInfo.modes[1]) : (DIA_IDX == ibcCiipIntraList[0] ? PLANAR_IDX : DIA_IDX);
#else
      ibcCiipIntraList[0] = PLANAR_IDX;
      ibcCiipIntraList[1] = DIA_IDX;
#endif
      cu.firstPU->intraDir[ChannelType::LUMA] = ibcCiipIntraList[cu.firstPU->ibcCiipIntraIdx];
      cu.firstPU->intraDir[ChannelType::CHROMA] = cu.firstPU->intraDir[ChannelType::LUMA];
    }
#endif
    m_pcIntraPred->geneIntrainterPred(cu);
#if JVET_AC0112_IBC_CIIP
    if (CU::isIBC(cu) && cu.firstPU->ibcCiipFlag)
    {
      cu.firstPU->intraDir[ChannelType::LUMA] = savedIntraDir[0];
      cu.firstPU->intraDir[ChannelType::CHROMA] = savedIntraDir[1];
    }
#endif
    // inter prediction
    CHECK(CU::isIBC(cu) && cu.firstPU->ciipFlag, "IBC and Ciip cannot be used together");
    CHECK(CU::isIBC(cu) && cu.affine, "IBC and Affine cannot be used together");
    CHECK(CU::isIBC(cu) && cu.geoFlag, "IBC and geo cannot be used together");
    CHECK(CU::isIBC(cu) && cu.firstPU->mmvdMergeFlag, "IBC and MMVD cannot be used together");
    const bool luma   = cu.Y().valid();
    const bool chroma = isChromaEnabled(cu.chromaFormat) && cu.Cb().valid();
#if INTER_LIC
    bool tempCIIP = cu.firstPU->ciipFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    cu.licInheritPara = tempCIIP && cu.firstPU->interDir == 3 ? false : cu.licInheritPara;
#endif
    bool isLicDMVR = false;
#if JVET_AG0276_NLIC
    Mv oriMv[2];
#if MULTI_PASS_DMVR
    if (cu.licFlag && cu.firstPU->bdmvrRefine)
    {
      oriMv[0] = cu.firstPU->mv[0];
      oriMv[1] = cu.firstPU->mv[1];
    }
#endif
    if (cu.altLMFlag && cu.firstPU->ciipFlag)
    {
      cu.firstPU->ciipFlag = false;
    }
#endif
    if (tempCIIP && cu.licFlag)
    {
      UnitArea localUnitArea(cu.chromaFormat, Area(0, 0, cu.lumaSize().width, cu.lumaSize().height));
      m_pcInterPred->m_predictionBeforeLIC = m_tmpStorageCtu->getBuf(localUnitArea);
      m_pcInterPred->m_storeBeforeLIC = true;
      cu.firstPU->ciipFlag = false;
#if INTER_LIC && MULTI_PASS_DMVR
      isLicDMVR = PU::checkBDMVRCondition(*cu.firstPU);
      if (isLicDMVR)
      {
        cu.firstPU->ciipFlag = true;
      }
#endif
    }
#endif
    if (luma && (chroma || !isChromaEnabled(cu.chromaFormat)))
    {
      m_pcInterPred->motionCompensateCu(cu, REF_PIC_LIST_X, true, true);
    }
    else
    {
#if JVET_AE0169_BIPREDICTIVE_IBC
      m_pcInterPred->motionCompensateCu(cu, REF_PIC_LIST_X, luma, chroma);
#else
      m_pcInterPred->motionCompensateCu(cu, REF_PIC_LIST_0, luma, chroma);
#endif
    }
#if INTER_LIC
    if (tempCIIP && cu.licFlag)
    {
      if (!isLicDMVR)
      {
        PelUnitBuf predBuf = cu.cs->getPredBuf(*cu.firstPU);
        UnitArea localUnitArea(cu.chromaFormat, Area(0, 0, cu.lumaSize().width, cu.lumaSize().height));
        m_pcInterPred->m_predictionBeforeLIC = m_tmpStorageCtu->getBuf(localUnitArea);
        predBuf.copyFrom(m_pcInterPred->m_predictionBeforeLIC);
      }
      m_pcInterPred->m_storeBeforeLIC = false;
      cu.firstPU->ciipFlag = true;
    }
#if JVET_AG0276_NLIC
    if (cu.altLMFlag)
    {
      cu.firstPU->ciipFlag = tempCIIP;
    }
#endif
#endif
#if MULTI_PASS_DMVR
    if (cu.firstPU->bdmvrRefine)
    {
#if INTER_LIC
      if (cu.licFlag == true)
      {
        memset((void*)m_pcInterPred->getBdofSubPuMvOffset(), 0, BDOF_SUBPU_MAX_NUM * sizeof(Mv));
      }
#endif
      PU::spanDmvrDeltaMvL0(*cu.firstPU, m_mvBufBDMVR[0], m_mvBufBDMVR[1], m_pcInterPred->getBdofSubPuMvOffset());
    }
#endif

#if MULTI_PASS_DMVR_EXTENSION
    CHECK(cu.firstPU->availableBdofRefinedMv != AFFINE_SUBPU_BDOF_NOT_APPLY, "this is not possible");
    if (m_pcInterPred->getDoAffineSubPuBdof() == true)
    {
      PU::setAffineBdofRefinedMotion(*cu.firstPU, m_mvBufDecAffineBDOF);
      m_pcInterPred->setDoAffineSubPuBdof(false);
    }
#endif
#if INTER_LIC || JVET_AC0112_IBC_LIC
#if INTER_LIC && (INTRA_OBMC && JVET_AC0112_IBC_LIC)
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    bool saveLic = ((cu.licInheritPara && !cu.firstPU->ciipFlag) || (cu.licFlag && !InterPrediction::disallowInterCiipLIC(cu, cu.firstPU->ciipFlag))) || (CU::isIBC(cu) && cu.ibcLicFlag && !(cu.firstPU->ibcCiipFlag || cu.firstPU->ibcGpmFlag));
#else
    bool saveLic = (cu.licFlag && !InterPrediction::disallowInterCiipLIC(cu, cu.firstPU->ciipFlag)) || (CU::isIBC(cu) && cu.ibcLicFlag && !(cu.firstPU->ibcCiipFlag || cu.firstPU->ibcGpmFlag));
#endif  
    m_pcInterPred->writeLicParamToExternal(saveLic, cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, true, cu.licScale, cu.licOffset); 
#elif INTER_LIC
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    bool saveLic = (cu.licInheritPara && !cu.firstPU->ciipFlag) || (cu.licFlag && !InterPrediction::disallowInterCiipLIC(cu, cu.firstPU->ciipFlag));
#else
    bool saveLic = cu.licFlag && !InterPrediction::disallowInterCiipLIC(cu, cu.firstPU->ciipFlag);
#endif    
    m_pcInterPred->writeLicParamToExternal(saveLic, cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, true, cu.licScale, cu.licOffset);
#else
    bool saveLic = CU::isIBC(cu) && cu.ibcLicFlag && !(cu.firstPU->ibcCiipFlag || cu.firstPU->ibcGpmFlag);
    m_pcInterPred->writeLicParamToExternal(saveLic, cu.firstPU->refIdx[0], cu.firstPU->refIdx[1], true, true, cu.licScale, cu.licOffset);
#endif
#endif
#if JVET_AG0276_NLIC
    if (!cu.cs->pcv->isEncoder)
    {
      if (CU::isSecLicParaNeeded(cu))
      {
        UnitArea localUnitArea(cu.chromaFormat, Area(0, 0, cu.lumaSize().width, cu.lumaSize().height));
        PelUnitBuf predBeforeMCAdjBuffer = m_pcInterPred->m_acPredBeforeLICBuffer[REF_PIC_LIST_0].getBuf(localUnitArea);

        if (CU::isAllowSecLicPara(cu))
        {
          if (CU::isPredRefined(cu))
          {
#if MULTI_PASS_DMVR
            Mv bufferedMv[2];
            if (cu.licFlag && cu.firstPU->bdmvrRefine)
            {
              bufferedMv[0] = cu.firstPU->mv[0];
              bufferedMv[1] = cu.firstPU->mv[1];
              cu.firstPU->mv[0] = oriMv[0];
              cu.firstPU->mv[1] = oriMv[1];
            }
#endif
#if INTER_LIC
            bool orgLicFlag = cu.licFlag;
            cu.licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            bool orgLicInheritedFlag = cu.licInheritPara;
            cu.licInheritPara = false;
#endif
#endif
            bool orgCiipFlag = cu.firstPU->ciipFlag;
            cu.firstPU->ciipFlag = false;
            m_pcInterPred->xPredWoRefinement(*cu.firstPU, predBeforeMCAdjBuffer);
#if INTER_LIC
            cu.licFlag = orgLicFlag;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
            cu.licInheritPara = orgLicInheritedFlag;
#endif
#endif
            cu.firstPU->ciipFlag = orgCiipFlag;
#if MULTI_PASS_DMVR
            if (cu.licFlag && cu.firstPU->bdmvrRefine)
            {
              cu.firstPU->mv[0] = bufferedMv[0];
              cu.firstPU->mv[1] = bufferedMv[1];
            }
#endif
          }
          else
          {
            predBeforeMCAdjBuffer.copyFrom(cu.cs->getPredBuf(*cu.firstPU));
          }
        }
#if ENABLE_OBMC
        else
        {
          if (cu.affine && cu.firstPU->mergeFlag && cu.cs->sps->getUseOBMC() && cu.obmcFlag && (cu.cs->sps->getUseAltLM() || cu.cs->sps->getUseAffAltLM()))
          {
            if (cu.obmcFlag && m_pcInterPred->isSCC(*cu.firstPU) && !CU::isTLCond(cu))
            {
              cu.obmcFlag = false;
            }
          }
        }
#endif
      }
    }
#endif
#if ENABLE_OBMC
    cu.isobmcMC = true;
    m_pcInterPred->subBlockOBMC(*cu.firstPU);
    cu.isobmcMC = false;
#endif
#if JVET_AG0276_NLIC && MULTI_PASS_DMVR
    if (cu.cs->pcv->isEncoder && cu.licFlag && cu.firstPU->bdmvrRefine)
    {
      cu.firstPU->mv[0] = oriMv[0];
      cu.firstPU->mv[1] = oriMv[1];
    }
#endif
  }
  if (cu.Y().valid())
  {
#if JVET_AC0112_IBC_CIIP
    if (CU::isIBC(cu) && cu.firstPU->ibcCiipFlag)
    {
      const UnitArea localUnitArea( cu.cs->area.chromaFormat, Area( 0, 0, cu.Y().width, cu.Y().height ) );
#if CIIP_EXTENSION
      m_pcIntraPred->geneWeightedPred( COMPONENT_Y, cu.cs->getPredBuf(*cu.firstPU).Y(), *cu.firstPU, cu.cs->getPredBuf(*cu.firstPU).Y(), m_pcIntraPred->getPredictorPtr2(COMPONENT_Y, 0, cu.firstPU->ciipPDPC), cu.cs->getPredBuf(*cu.firstPU).Y().width);
#else
      m_pcIntraPred->geneWeightedPred( COMPONENT_Y, cu.cs->getPredBuf(*cu.firstPU).Y(), *cu.firstPU, cu.cs->getPredBuf(*cu.firstPU).Y(), m_pcIntraPred->getPredictorPtr2(COMPONENT_Y, 0), cu.cs->getPredBuf(*cu.firstPU).Y().width);
#endif                                     
#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
      if( isChromaEnabled( cu.chromaFormat ) && cu.Cb().valid())
#else
      if( isChromaEnabled( cu.chromaFormat ) && cu.Cb().valid() && cu.chromaSize().width > 2 )
#endif
      {
#if CIIP_EXTENSION
        m_pcIntraPred->geneWeightedPred( COMPONENT_Cb, cu.cs->getPredBuf(*cu.firstPU).Cb(), *cu.firstPU, cu.cs->getPredBuf(*cu.firstPU).Cb(), m_pcIntraPred->getPredictorPtr2(COMPONENT_Cb, 0, cu.firstPU->ciipPDPC), cu.cs->getPredBuf(*cu.firstPU).Cb().width);
        m_pcIntraPred->geneWeightedPred( COMPONENT_Cr, cu.cs->getPredBuf(*cu.firstPU).Cr(), *cu.firstPU, cu.cs->getPredBuf(*cu.firstPU).Cr(), m_pcIntraPred->getPredictorPtr2(COMPONENT_Cr, 0, cu.firstPU->ciipPDPC), cu.cs->getPredBuf(*cu.firstPU).Cr().width);
#else
        m_pcIntraPred->geneWeightedPred( COMPONENT_Cb, cu.cs->getPredBuf(*cu.firstPU).Cb(), *cu.firstPU, cu.cs->getPredBuf(*cu.firstPU).Cb(), m_pcIntraPred->getPredictorPtr2(COMPONENT_Cb, 0), cu.cs->getPredBuf(*cu.firstPU).Cb().width );
        m_pcIntraPred->geneWeightedPred( COMPONENT_Cr, cu.cs->getPredBuf(*cu.firstPU).Cr(), *cu.firstPU, cu.cs->getPredBuf(*cu.firstPU).Cr(), m_pcIntraPred->getPredictorPtr2(COMPONENT_Cr, 0), cu.cs->getPredBuf(*cu.firstPU).Cr().width );
#endif
      }
    }
#endif
    CU::saveMotionForHmvp(cu);
  }
  if (cu.firstPU->ciipFlag)
  {
    if (cu.cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
      cu.cs->getPredBuf(*cu.firstPU).Y().rspSignal(m_pcReshape->getFwdLUT());
    }
#if CIIP_EXTENSION
    m_pcIntraPred->geneWeightedPred(cu.cs->getPredBuf(*cu.firstPU).Y(), *cu.firstPU, m_pcIntraPred->getPredictorPtr2(COMPONENT_Y, 0, cu.firstPU->ciipPDPC), ChannelType::LUMA);
#else
    m_pcIntraPred->geneWeightedPred(cu.cs->getPredBuf(*cu.firstPU).Y(), *cu.firstPU, m_pcIntraPred->getPredictorPtr2(COMPONENT_Y, 0), ChannelType::LUMA);
#endif

#if INTRA_RM_SMALL_BLOCK_SIZE_CONSTRAINTS
    if (isChromaEnabled(cu.chromaFormat))
#else
    if (isChromaEnabled(cu.chromaFormat) && cu.chromaSize().width > 2)
#endif
    {
#if CIIP_EXTENSION
      m_pcIntraPred->geneWeightedPred(cu.cs->getPredBuf(*cu.firstPU).Cb(), *cu.firstPU, m_pcIntraPred->getPredictorPtr2(COMPONENT_Cb, 0, cu.firstPU->ciipPDPC), ChannelType::CHROMA);
      m_pcIntraPred->geneWeightedPred(cu.cs->getPredBuf(*cu.firstPU).Cr(), *cu.firstPU, m_pcIntraPred->getPredictorPtr2(COMPONENT_Cr, 0, cu.firstPU->ciipPDPC), ChannelType::CHROMA);
#else
      m_pcIntraPred->geneWeightedPred(cu.cs->getPredBuf(*cu.firstPU).Cb(), *cu.firstPU,m_pcIntraPred->getPredictorPtr2(COMPONENT_Cb, 0));
      m_pcIntraPred->geneWeightedPred(cu.cs->getPredBuf(*cu.firstPU).Cr(), *cu.firstPU,m_pcIntraPred->getPredictorPtr2(COMPONENT_Cr, 0));
#endif
    }
  }

  DTRACE    ( g_trace_ctx, D_TMP, "pred " );
  DTRACE_CRC( g_trace_ctx, D_TMP, *cu.cs, cu.cs->getPredBuf( cu ), &cu.Y() );
  // inter recon
  xDecodeInterTexture(cu);

  // clip for only non-zero cbf case
  CodingStructure &cs = *cu.cs;

#if NNVC_USE_PRED
  cs.getPredBufCustom(cu).copyFrom(cs.getPredBuf(cu));
#endif

#if !(INTER_CCCM || SIGN_PREDICTION)
  if (cu.rootCbf)
  {
#if REUSE_CU_RESULTS
    const CompArea &area = cu.blocks[COMPONENT_Y];
    CompArea    tmpArea(COMPONENT_Y, area.chromaFormat, Position(0, 0), area.size());
    PelBuf tmpPred;
#endif
#if NNVC_USE_PRED
    cs.getPredBufCustom(cu).copyFrom(cs.getPredBuf(cu));
#endif
    if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
#if REUSE_CU_RESULTS
      if (cs.pcv->isEncoder)
      {
        tmpPred = m_tmpStorageCtu->getBuf(tmpArea);
        tmpPred.copyFrom(cs.getPredBuf(cu).get(COMPONENT_Y));
      }
#endif
      if (!cu.firstPU->ciipFlag && !CU::isIBC(cu)
#if GPM_EXTENSION
        && !cu.firstPU->gpmIntraFlag
#endif
        )
      {
        cs.getPredBuf(cu).get(COMPONENT_Y).rspSignal(m_pcReshape->getFwdLUT());
      }
    }
#if JVET_AG0145_ADAPTIVE_CLIPPING
    ClpRngs clpRngs = cs.slice->clpRngs();
    if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
      std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
      clpRngs.comp[COMPONENT_Y].min = fwdLUT[cs.slice->getLumaPelMin()];
      clpRngs.comp[COMPONENT_Y].max = fwdLUT[cs.slice->getLumaPelMax()];
    }
    else
    {
      clpRngs.comp[COMPONENT_Y].min = cs.slice->getLumaPelMin();
      clpRngs.comp[COMPONENT_Y].max = cs.slice->getLumaPelMax();
    }
#if KEEP_PRED_AND_RESI_SIGNALS || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION \
  || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    cs.getRecoBuf(cu).reconstruct(cs.getPredBuf(cu), cs.getResiBuf(cu), clpRngs);
#else
    cs.getResiBuf(cu).reconstruct(cs.getPredBuf(cu), cs.getResiBuf(cu), clpRngs);
    cs.getRecoBuf(cu).copyFrom(cs.getResiBuf(cu));
#endif
#else
#if KEEP_PRED_AND_RESI_SIGNALS || JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION \
  || JVET_AF0197_CCALF_LUMA_RESI_INPUT || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    cs.getRecoBuf( cu ).reconstruct( cs.getPredBuf( cu ), cs.getResiBuf( cu ), cs.slice->clpRngs() );
#else
    cs.getResiBuf( cu ).reconstruct( cs.getPredBuf( cu ), cs.getResiBuf( cu ), cs.slice->clpRngs() );
    cs.getRecoBuf( cu ).copyFrom   (                      cs.getResiBuf( cu ) );
#endif
#endif
    if (cs.slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
    {
#if REUSE_CU_RESULTS
      if (cs.pcv->isEncoder)
      {
        cs.getPredBuf(cu).get(COMPONENT_Y).copyFrom(tmpPred);
      }
#endif
    }
  }
  else
  {
#if NNVC_USE_PRED
    cs.getPredBufCustom(cu).copyClip(cs.getPredBuf(cu), cs.slice->clpRngs());
#endif
#if JVET_AG0145_ADAPTIVE_CLIPPING
    ClpRngs clpRngs = cu.slice->clpRngs();
    if (cs.picHeader->getLmcsEnabledFlag()) // LMCS enabled
    {
      if (m_pcReshape->getCTUFlag() && !cu.firstPU->ciipFlag && !CU::isIBC(cu)
#if GPM_EXTENSION
        && !cu.firstPU->gpmIntraFlag
#endif
        )
      {
        clpRngs.comp[COMPONENT_Y].min = cu.cs->slice->getLumaPelMin();
        clpRngs.comp[COMPONENT_Y].max = cu.cs->slice->getLumaPelMax();
      }
      else
      {
        std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
        clpRngs.comp[COMPONENT_Y].min = fwdLUT[cu.cs->slice->getLumaPelMin()];
        clpRngs.comp[COMPONENT_Y].max = fwdLUT[cu.cs->slice->getLumaPelMax()];
      }
    }
    else
    {
      clpRngs.comp[COMPONENT_Y].min = cu.cs->slice->getLumaPelMin();
      clpRngs.comp[COMPONENT_Y].max = cu.cs->slice->getLumaPelMax();
    }
    cs.getRecoBuf(cu).copyClip(cs.getPredBuf(cu), clpRngs);
#else
    cs.getRecoBuf(cu).copyClip(cs.getPredBuf(cu), cs.slice->clpRngs());
    if (CU::isLmcsEnabled(cu, COMPONENT_Y, m_pcReshape->getCTUFlag()))
    {
      cs.getRecoBuf(cu).get(COMPONENT_Y).rspSignal(m_pcReshape->getFwdLUT());
    }
  }
#if JVET_AA0070_RRIBC
  if (CU::isIBC(cu) && cu.rribcFlipType)
  {
    cu.cs->getRecoBuf(cu).get(COMPONENT_Y).flipSignal(cu.rribcFlipType == 1);
    if (isChromaEnabled(cu.chromaFormat) && cu.Cb().valid())
    {
      cu.cs->getRecoBuf(cu).get(COMPONENT_Cb).flipSignal(cu.rribcFlipType == 1);
      cu.cs->getRecoBuf(cu).get(COMPONENT_Cr).flipSignal(cu.rribcFlipType == 1);
    }
  }
#endif
#endif
#endif
#if JVET_AG0276_NLIC
  if (!cu.cs->pcv->isEncoder)
  {
#if ENABLE_OBMC
    if (cu.altLMFlag)
    {
      cu.secAltLMParaUnit = cu.altLMParaUnit;
    }
    else
    {
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
      cu.secAltLMParaUnit.resetAltLinearModel();
#else
      cu.secAltLMParaUnit = cu.altLMParaUnit;
#endif
    }
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
    cu.altLMParaUnit.resetAltLinearModel();
#endif
    if (CU::isSecLicParaNeeded(cu) && CU::isAllowSecLicPara(cu))
    {
      UnitArea localUnitArea(cu.chromaFormat, Area(0, 0, cu.lumaSize().width, cu.lumaSize().height));
      PelUnitBuf predBeforeMCAdjBuffer = m_pcInterPred->m_acPredBeforeLICBuffer[REF_PIC_LIST_0].getBuf(localUnitArea);
      PelUnitBuf recBuf = m_pcInterPred->m_acPredBeforeLICBuffer[REF_PIC_LIST_1].getBuf(localUnitArea);
      recBuf.copyFrom(cu.cs->getRecoBuf(*cu.firstPU));
      if (cu.cs->slice->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag())
      {
        recBuf.Y().rspSignal(m_pcInterPred->m_pcReshape->getInvLUT());
      }
#if INTER_LIC
      m_pcInterPred->xDevSecLicPara<false>(cu, predBeforeMCAdjBuffer, recBuf);
#else
      m_pcInterPred->xDevSecLicPara(cu, predBeforeMCAdjBuffer, recBuf);
#endif
#if INTER_LIC
      m_pcInterPred->xDevSecLicPara<true>(cu, predBeforeMCAdjBuffer, recBuf);
      if ((cu.altLMBRParaUnit.scale[COMPONENT_Y] == cu.altLMParaUnit.scale[COMPONENT_Y]) && (cu.altLMBRParaUnit.offset[COMPONENT_Y] == cu.altLMParaUnit.offset[COMPONENT_Y]))
      {
        cu.altLMBRParaUnit.resetAltLinearModel();
      }
#endif
    }
  }
#endif
  DTRACE    ( g_trace_ctx, D_TMP, "reco " );
  DTRACE_CRC( g_trace_ctx, D_TMP, *cu.cs, cu.cs->getRecoBuf( cu ), &cu.Y() );

  cs.setDecomp(cu);
}

void DecCu::xDecodeInterTU( TransformUnit & currTU, const ComponentID compID )
{
  if (!currTU.blocks[compID].valid())
  {
    return;
  }

  const CompArea &area = currTU.blocks[compID];

  CodingStructure& cs = *currTU.cs;

  //===== inverse transform =====
  PelBuf resiBuf  = cs.getResiBuf(area);

  QpParam cQP(currTU, compID);

#if SIGN_PREDICTION
  bool bJccrWithCr = currTU.jointCbCr && !(currTU.jointCbCr >> 1);
  bool bIsJccr     = currTU.jointCbCr && isChroma(compID);
  ComponentID signPredCompID = bIsJccr ? (bJccrWithCr ? COMPONENT_Cr : COMPONENT_Cb): compID;

  bool reshapeChroma = cs.slice->getPicHeader()->getLmcsEnabledFlag() && isChroma(signPredCompID) 
                       && TU::getCbf(currTU, signPredCompID) && cs.slice->getPicHeader()->getLmcsChromaResidualScaleFlag() 
                       && currTU.blocks[signPredCompID].width * currTU.blocks[signPredCompID].height > 4;
  bool lmcsEnable = CU::isLmcsEnabled(*currTU.cu, compID, m_pcReshape->getCTUFlag());
  if (lmcsEnable)
  {
    cs.picture->getRecoBuf(currTU.blocks[COMPONENT_Y]).copyFrom(cs.getPredBuf(currTU.blocks[COMPONENT_Y]));
    cs.getPredBuf(currTU.blocks[COMPONENT_Y]).rspSignal(m_pcReshape->getFwdLUT());
  }
  m_pcTrQuant->predCoeffSigns(currTU, compID, reshapeChroma);
  if (lmcsEnable)
  {
    cs.getPredBuf(currTU.blocks[COMPONENT_Y]).copyFrom(cs.picture->getRecoBuf(currTU.blocks[COMPONENT_Y]));
  }
#endif

  if( currTU.jointCbCr && isChroma(compID) )
  {
    if( compID == COMPONENT_Cb )
    {
      PelBuf resiCr = cs.getResiBuf( currTU.blocks[ COMPONENT_Cr ] );
      if( currTU.jointCbCr >> 1 )
      {
        m_pcTrQuant->invTransformNxN( currTU, COMPONENT_Cb, resiBuf, cQP );
      }
      else
      {
        QpParam qpCr(currTU, COMPONENT_Cr);
        m_pcTrQuant->invTransformNxN( currTU, COMPONENT_Cr, resiCr, qpCr );
      }
      m_pcTrQuant->invTransformICT( currTU, resiBuf, resiCr );
    }
  }
  else if (TU::getCbf(currTU, compID))
  {
    m_pcTrQuant->invTransformNxN( currTU, compID, resiBuf, cQP );
  }
  else
  {
    resiBuf.fill( 0 );
  }


  //===== reconstruction =====
  const Slice           &slice = *cs.slice;
  if (!currTU.cu->colorTransform && slice.getLmcsEnabledFlag() && isChroma(compID) && (TU::getCbf(currTU, compID) || currTU.jointCbCr)
   && slice.getPicHeader()->getLmcsChromaResidualScaleFlag() && currTU.blocks[compID].width * currTU.blocks[compID].height > 4)
  {
    resiBuf.scaleSignal(currTU.getChromaAdj(), 0, currTU.cu->cs->slice->clpRng(compID));
  }
#if INTER_CCCM || SIGN_PREDICTION
  int firstComponent = compID;
  int lastComponent = compID;

  if (currTU.jointCbCr && isChroma(compID))
  {
    if (compID == COMPONENT_Cb)
    {
      firstComponent = MAX_INT;
    }
    else
    {
      firstComponent -= 1;
    }
  }
  for (auto i = firstComponent; i <= lastComponent; ++i)
  {
    ComponentID currCompID = (ComponentID)i;
    PelBuf compResiBuf = cs.getResiBuf(currTU.blocks[currCompID]);

    if (CU::isLmcsEnabled(*currTU.cu, currCompID, m_pcReshape->getCTUFlag()))
    {
      PelBuf picRecoBuff = currTU.cs->picture->getRecoBuf(currTU.blocks[currCompID]);
      picRecoBuff.rspSignal(cs.getPredBuf(currTU.blocks[currCompID]), m_pcReshape->getFwdLUT());
#if JVET_AG0145_ADAPTIVE_CLIPPING
      ClpRng clpRng = currTU.cu->cs->slice->clpRng(currCompID);
      if (currCompID == COMPONENT_Y)
      {
        std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
        clpRng.min = fwdLUT[currTU.cu->cs->slice->getLumaPelMin()];
        clpRng.max = fwdLUT[currTU.cu->cs->slice->getLumaPelMax()];
      }
      currTU.cs->getRecoBuf( currTU.blocks[currCompID] ).reconstruct( picRecoBuff, compResiBuf, clpRng);
#else
      currTU.cs->getRecoBuf(currTU.blocks[currCompID]).reconstruct(picRecoBuff, compResiBuf, currTU.cu->cs->slice->clpRng(currCompID));
#endif
    }
    else
    {
#if JVET_AG0145_ADAPTIVE_CLIPPING
      ClpRng clpRng = currTU.cu->cs->slice->clpRng(currCompID);
      if (currCompID == COMPONENT_Y)
      {
        if (cs.slice->getSPS()->getUseLmcs() && cs.picHeader->getLmcsEnabledFlag())
        {
          std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
          clpRng.min = fwdLUT[currTU.cu->cs->slice->getLumaPelMin()];
          clpRng.max = fwdLUT[currTU.cu->cs->slice->getLumaPelMax()];
        }
        else
        {
          clpRng.min = currTU.cu->cs->slice->getLumaPelMin();
          clpRng.max = currTU.cu->cs->slice->getLumaPelMax();
        }
      }
      currTU.cs->getRecoBuf( currTU.blocks[currCompID] ).reconstruct( cs.getPredBuf( currTU.blocks[currCompID] ), compResiBuf, clpRng);
#else
      currTU.cs->getRecoBuf(currTU.blocks[currCompID]).reconstruct(cs.getPredBuf(currTU.blocks[currCompID]), compResiBuf, currTU.cu->cs->slice->clpRng(currCompID));
#endif
#if JVET_AA0070_RRIBC
      if (CU::isIBC(*currTU.cu) && currTU.cu->rribcFlipType)
      {
        currTU.cs->getRecoBuf(currTU.blocks[currCompID]).flipSignal(currTU.cu->rribcFlipType == 1);
      }
#endif
    }
  }
#endif
}

void DecCu::xDecodeInterTexture(CodingUnit &cu)
{
  if( !cu.rootCbf )
  {
#if JVET_AD0222_ALF_RESI_CLASS || JVET_AJ0188_CODING_INFO_CLASSIFICATION || JVET_AF0197_CCALF_LUMA_RESI_INPUT \
  || JVET_AC0162_ALF_RESIDUAL_SAMPLES_INPUT
    cu.cs->getResiBuf(cu).bufs[0].fill(0);
#endif
#if INTER_CCCM || SIGN_PREDICTION
    CodingStructure &cs = *cu.cs;
#if NNVC_USE_PRED
    cs.getPredBufCustom(cu).copyClip(cs.getPredBuf(cu), cs.slice->clpRngs());
#endif
    cs.getRecoBuf(cu).copyClip(cs.getPredBuf(cu), cs.slice->clpRngs());
    if (CU::isLmcsEnabled(cu, COMPONENT_Y, m_pcReshape->getCTUFlag()))
    {
      cs.getRecoBuf(cu).get(COMPONENT_Y).rspSignal(m_pcReshape->getFwdLUT());
    }
#if JVET_AG0145_ADAPTIVE_CLIPPING
    ClpRng clpRng = cs.slice->clpRng(COMPONENT_Y);
    if (cs.slice->getSPS()->getUseLmcs() && cs.slice->getLmcsEnabledFlag())
    {
      std::vector<Pel>& fwdLUT = m_pcReshape->getFwdLUT();
      clpRng.min = fwdLUT[cs.slice->getLumaPelMin()];
      clpRng.max = fwdLUT[cs.slice->getLumaPelMax()];
    }
    else
    {
      clpRng.min = cs.slice->getLumaPelMin();
      clpRng.max = cs.slice->getLumaPelMax();
    }
    cs.getRecoBuf(cu).get(COMPONENT_Y).reconstruct(cs.getRecoBuf(cu).get(COMPONENT_Y), cs.getResiBuf(cu).get(COMPONENT_Y), clpRng);
#endif
#if JVET_AA0070_RRIBC
    if (CU::isIBC(cu) && cu.rribcFlipType)
    {
#if !JVET_AH0066_JVET_AH0202_CCP_MERGE_LUMACBF0
      cu.cs->getRecoBuf(cu).get(COMPONENT_Y).flipSignal(cu.rribcFlipType == 1);
#endif
      if (isChromaEnabled(cu.chromaFormat) && cu.Cb().valid())
      {
        cu.cs->getRecoBuf(cu).get(COMPONENT_Cb).flipSignal(cu.rribcFlipType == 1);
        cu.cs->getRecoBuf(cu).get(COMPONENT_Cr).flipSignal(cu.rribcFlipType == 1);
      }
    }
#endif
#endif
    return;
  }

#if JVET_AG0061_INTER_LFNST_NSPT && DERIVE_VIPM
  if (cu.lfnstIdx)
  {
#if JVET_AI0050_SBT_LFNST
    if (cu.cs->sps->getUseSbtLfnst() && cu.sbtInfo)
    {
      Position pos(0, 0);
      Size size(0, 0);
      int sbtIdx = cu.getSbtIdx();
      int sbtPos = cu.getSbtPos();
      CU::getSbtPosAndSize(cu, pos, size, CU::getSbtMode(sbtIdx, sbtPos));
      PelBuf subBuf = cu.cs->getPredBuf(*cu.firstPU).Y().subBuf(pos, size);
      cu.dimdDerivedIntraDir = m_pcIntraPred->deriveIpmForTransform(cu, subBuf
#if JVET_AI0050_INTER_MTSS
        , cu.dimdDerivedIntraDir2nd
#endif
        , true
      );
    }
    else
    {
#endif
      cu.dimdDerivedIntraDir = m_pcIntraPred->deriveIpmForTransform(cu, cu.cs->getPredBuf(*cu.firstPU).Y()
#if JVET_AI0050_INTER_MTSS
        , cu.dimdDerivedIntraDir2nd
#endif
        , true
      );
#if JVET_AI0050_SBT_LFNST
    }
#endif
  }
#endif
  const uint32_t uiNumVaildComp = getNumberValidComponents(cu.chromaFormat);
  if (cu.colorTransform)
  {
    CodingStructure  &cs = *cu.cs;
    const Slice &slice = *cs.slice;
    for (auto& currTU : CU::traverseTUs(cu))
    {
      for (uint32_t ch = 0; ch < uiNumVaildComp; ch++)
      {
        const ComponentID compID = ComponentID(ch);
        if (slice.getLmcsEnabledFlag() && slice.getPicHeader()->getLmcsChromaResidualScaleFlag() && (compID == COMPONENT_Y))
        {
          const CompArea &areaY = currTU.blocks[COMPONENT_Y];
          int adj = m_pcReshape->calculateChromaAdjVpduNei(currTU, areaY);
          currTU.setChromaAdj(adj);
        }
        xDecodeInterTU(currTU, compID);
      }

      cs.getResiBuf(currTU).colorSpaceConvert(cs.getResiBuf(currTU), false, cu.cs->slice->clpRng(COMPONENT_Y));
      if (slice.getLmcsEnabledFlag() && slice.getPicHeader()->getLmcsChromaResidualScaleFlag() && currTU.blocks[COMPONENT_Cb].width * currTU.blocks[COMPONENT_Cb].height > 4)
      {
        cs.getResiBuf(currTU.blocks[COMPONENT_Cb]).scaleSignal(currTU.getChromaAdj(), 0, currTU.cu->cs->slice->clpRng(COMPONENT_Cb));
        cs.getResiBuf(currTU.blocks[COMPONENT_Cr]).scaleSignal(currTU.getChromaAdj(), 0, currTU.cu->cs->slice->clpRng(COMPONENT_Cr));
      }
    }
  }
  else
  {
#if SIGN_PREDICTION
    for (auto& currTU: CU::traverseTUs(cu))
    {
      for (uint32_t ch = 0; ch < uiNumVaildComp; ch++)
      {
        const ComponentID compID = ComponentID(ch);
#else
    for (uint32_t ch = 0; ch < uiNumVaildComp; ch++)
    {
      const ComponentID compID = ComponentID(ch);

      for (auto &currTU: CU::traverseTUs(cu))
      {
#endif
        CodingStructure &cs    = *cu.cs;
        const Slice     &slice = *cs.slice;
#if INTER_CCCM
        if (currTU.interCccm && compID == COMPONENT_Cb && currTU.blocks[COMPONENT_Cb].valid())
        {
          PelStorage tmpInterCccmStorage;
          tmpInterCccmStorage.create(ChromaFormat::_400, currTU.blocks[COMPONENT_Y]);
          tmpInterCccmStorage.getBuf(COMPONENT_Y).copyFrom(cs.getPredBuf(currTU.blocks[COMPONENT_Y]));
          if (cs.picHeader->getLmcsEnabledFlag() && m_pcReshape->getCTUFlag() && !cu.firstPU->ciipFlag 
#if GPM_EXTENSION
            && !cu.firstPU->gpmIntraFlag 
#endif
            && !CU::isIBC(cu))
          {
            tmpInterCccmStorage.getBuf(COMPONENT_Y).rspSignal(m_pcReshape->getFwdLUT());
          }

          PelBuf bufCb = cs.getPredBuf(currTU.blocks[COMPONENT_Cb]);
          PelBuf bufCr = cs.getPredBuf(currTU.blocks[COMPONENT_Cr]);

          const bool valid = m_pcInterPred->deriveInterCccmPrediction(&currTU, tmpInterCccmStorage.getBuf(COMPONENT_Y), cs.getRecoBuf(currTU.blocks[COMPONENT_Y]), bufCb, bufCr, bufCb, bufCr);

          CHECK(!valid, "invalid inter cccm");
          cs.getRecoBuf(currTU.blocks[COMPONENT_Cb]).copyClip(cs.getPredBuf(currTU.blocks[COMPONENT_Cb]), cs.slice->clpRng(COMPONENT_Cb));
          cs.getRecoBuf(currTU.blocks[COMPONENT_Cr]).copyClip(cs.getPredBuf(currTU.blocks[COMPONENT_Cr]), cs.slice->clpRng(COMPONENT_Cr));
        }
#endif
        if (slice.getLmcsEnabledFlag() && slice.getPicHeader()->getLmcsChromaResidualScaleFlag()
            && (compID == COMPONENT_Y) && (currTU.cbf[COMPONENT_Cb] || currTU.cbf[COMPONENT_Cr]))
        {
#if LMCS_CHROMA_CALC_CU
          const CompArea &areaY = currTU.cu->blocks[COMPONENT_Y];
#else
          const CompArea &areaY = currTU.blocks[COMPONENT_Y];
#endif
          int             adj   = m_pcReshape->calculateChromaAdjVpduNei(currTU, areaY);
          currTU.setChromaAdj(adj);
        }
        xDecodeInterTU(currTU, compID);
#if SIGN_PREDICTION
        if (cs.pcv->isEncoder && cs.sps->getNumPredSigns() > 0)
        {
          PelBuf picRecoBuff = currTU.cs->picture->getRecoBuf(currTU.blocks[compID]);
          picRecoBuff.copyFrom(currTU.cs->getRecoBuf(currTU.blocks[compID]));
        }
#endif
      }
    }
  }
}

void DecCu::xDeriveCuMvs(CodingUnit &cu)
{
  for( auto &pu : CU::traversePUs( cu ) )
  {
    MergeCtx mrgCtx;
#if JVET_AG0276_NLIC
    AltLMMergeCtx AltLmMrgCtx;
    AltLMAffineMergeCtx AltLmAffMrgCtx;
    AltLmAffMrgCtx.init();
#endif
#if RExt__DECODER_DEBUG_TOOL_STATISTICS
    if( pu.cu->affine)
    {
      CodingStatistics::IncrementStatisticTool( CodingStatisticsClassType{ STATS__TOOL_AFF, pu.Y().width, pu.Y().height } );
    }
#endif
    if( pu.mergeFlag )
    {
#if MULTI_HYP_PRED
#if REUSE_CU_RESULTS
      CHECK(!cu.cs->pcv->isEncoder && cu.skip && !pu.addHypData.empty(), "Dec: additional hypotheseis signalled in SKIP mode");
      CHECK(cu.skip && pu.numSignalledHyps, "additional hypotheseis signalled in SKIP mode");
      // save signalled add hyp data, to put it at the end after merging
      const int signaledIdx = (int)pu.addHypData.size() - pu.numSignalledHyps;
      MultiHypVec addHypData = { std::begin(pu.addHypData) + signaledIdx, std::end(pu.addHypData)};
#else
      CHECK(cu.skip && !pu.addHypData.empty(), "additional hypotheseis signalled in SKIP mode");
      // save signalled add hyp data, to put it at the end after merging
      auto addHypData = std::move(pu.addHypData);
#endif
      pu.addHypData.clear();
      pu.numAddHyps = 0;
      pu.numSignalledHyps = 0;
#endif
      if (pu.mmvdMergeFlag || pu.cu->mmvdSkip)
      {
        CHECK(pu.ciipFlag, "invalid Ciip");
        if (pu.cs->sps->getSbTMVPEnabledFlag())
        {
          Size bufSize = g_miScaling.scale(pu.lumaSize());
          mrgCtx.subPuMvpMiBuf = MotionBuf(m_SubPuDecMiBuf, bufSize);
        }
#if JVET_AL0160_SBSMVP
        if(pu.cs->sps->getSpatialMVPEnabledFlag())
        {
          Size bufSize = g_miScaling.scale(pu.lumaSize());
          for (int i = 0; i < NUM_SUB_SMVP; i++)
          {
            mrgCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuDecMiBuf[i], bufSize);
          }
        }
#endif

        PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            m_pcInterPred,
#endif
            pu, mrgCtx, 1, pu.mmvdMergeIdx.pos.baseIdx + 1);
        PU::getInterMMVDMergeCandidates(pu, mrgCtx);
        mrgCtx.setMmvdMergeCandiInfo(pu, pu.mmvdMergeIdx);
        PU::spanMotionInfo(pu, mrgCtx);
      }
      else
      {
        if( pu.cu->geoFlag )
        {
#if GPM_EXTENSION
          if (pu.gpmAffFlag[0] || pu.gpmAffFlag[1])
          {
            PU::getGeoAffMergeCandidates(pu, m_geoAffMrgCtx, m_pcInterPred);
          }
#endif
          PU::getGeoMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              m_pcInterPred,
#endif
              pu, m_geoMrgCtx);
        }
        else if (pu.cu->affine)
        {
          AffineMergeCtx affineMergeCtx;
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
          RefineTmvpSbTmvpParams*    decSbTmvpParams    = new RefineTmvpSbTmvpParams   [1/*SUB_TMVP_NUM*/];
          RefineTmvpSbTmvpSubParams* decSbTmvpSubParams = new RefineTmvpSbTmvpSubParams[1/*SUB_TMVP_NUM*/ * (pu.lumaSize().area() >> 4)];
#endif
#if INTER_LIC
          AffineMergeCtx affineMergeCtxOppositeLic;
#endif
          if (pu.cs->sps->getSbTMVPEnabledFlag())
          {
            Size bufSize          = g_miScaling.scale(pu.lumaSize());
            mrgCtx.subPuMvpMiBuf  = MotionBuf(m_SubPuDecMiBuf, bufSize);
            affineMergeCtx.mrgCtx = &mrgCtx;
          }
#if JVET_AL0160_SBSMVP
          if(pu.cs->sps->getSpatialMVPEnabledFlag())
          {
            Size bufSize = g_miScaling.scale(pu.lumaSize());
            for (int i = 0; i < NUM_SUB_SMVP; i++)
            {
              mrgCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuDecMiBuf[i], bufSize);
            }
            affineMergeCtx.mrgCtx = &mrgCtx;
          }
#endif
#if JVET_AG0276_NLIC
          if (pu.cu->altLMFlag)
          {
            if (!pu.affineOppositeLic)
            {
              PU::getAltLMAffineMergeCand(pu, AltLmAffMrgCtx);
            }
            else
            {
              PU::getAltLMBRAffineMergeCand(pu, AltLmAffMrgCtx);
            }
          }
          else
          {
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
            if (pu.affBMMergeFlag)
            {
              PU::getBMAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                  m_pcInterPred,
#endif
                  pu, affineMergeCtx, -1);
            }
            else
            {
#endif
#if AFFINE_MMVD
          PU::getAffineMergeCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
              m_pcInterPred, decSbTmvpParams, decSbTmvpSubParams,
#endif
              pu, affineMergeCtx, (pu.afMmvdFlag ? pu.afMmvdBaseIdx : pu.mergeIdx), pu.afMmvdFlag
#if GPM_EXTENSION || INTER_LIC
#if INTER_LIC
                               , pu.affineOppositeLic
#else
                               , false
#endif
#endif
          );
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
          }
#endif
#if JVET_AG0276_NLIC
          }
#endif
#if JVET_AG0276_NLIC
          if (!pu.cu->altLMFlag)
          {
#endif
            if (pu.afMmvdFlag)
            {
              pu.mergeIdx = PU::getMergeIdxFromAfMmvdBaseIdx(affineMergeCtx, pu.afMmvdBaseIdx);
              CHECK(pu.mergeIdx >= pu.cu->slice->getPicHeader()->getMaxNumAffineMergeCand(), "Affine MMVD mode doesn't have a valid base candidate!");
              // note: affineMergeCtx.mvFieldNeighbours[pu.mergeIdx] is overwritten here
#if !AFFINE_DMVR
              PU::getAfMmvdMvf(pu, affineMergeCtx, affineMergeCtx.mvFieldNeighbours[pu.mergeIdx], pu.mergeIdx, pu.afMmvdStep, pu.afMmvdDir);
#endif
            }
#else
            PU::getAffineMergeCand(pu, affineMergeCtx, pu.mergeIdx
#if INTER_LIC
                                 , pu.affineOppositeLic
#endif 
            );
#endif
#if INTER_LIC
            if (pu.affineOppositeLic
#if AFFINE_MMVD
              && !pu.afMmvdFlag
#endif
              )
            {
              int cnt = 0;
              affineMergeCtxOppositeLic = affineMergeCtx;
              affineMergeCtx.numValidMergeCand = 0;
#if JVET_AG0276_NLIC && SKIP_ZERO_PAD_CAND
              affineMergeCtx.numCandToTestEnc = 0;
              for (int i = 0; i < affineMergeCtxOppositeLic.numCandToTestEnc; i++)
#else
              for (int i = 0; i < affineMergeCtxOppositeLic.maxNumMergeCand; i++)
#endif
              {
                if (affineMergeCtxOppositeLic.mergeType[i] == MergeType::DEFAULT_N)
                {
                  for (int mvNum = 0; mvNum < 3; mvNum++)
                  {
                    for (int list = 0; list < 2; list++)
                    {
                      affineMergeCtx.mvFieldNeighbours[cnt][mvNum][list] = affineMergeCtxOppositeLic.mvFieldNeighbours[i][mvNum][list];
                    }
                  }
                  affineMergeCtx.interDirNeighbours[cnt] = affineMergeCtxOppositeLic.interDirNeighbours[i];
                  affineMergeCtx.affineType[cnt] = affineMergeCtxOppositeLic.affineType[i];
                  affineMergeCtx.mergeType[cnt] = affineMergeCtxOppositeLic.mergeType[i];
#if BCW_LIC_COMBO_OFF
                  affineMergeCtx.bcwIdx[cnt] = BCW_DEFAULT;
#else
                  affineMergeCtx.bcwIdx[cnt] = affineMergeCtxOppositeLic.bcwIdx[i];
#endif
                  affineMergeCtx.licFlags[cnt] = !affineMergeCtxOppositeLic.licFlags[i];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
                  affineMergeCtx.licInheritPara[cnt] = false;
#endif
#if JVET_AG0276_NLIC
                  affineMergeCtx.altLMFlag[cnt] = affineMergeCtxOppositeLic.altLMFlag[i];
                  affineMergeCtx.altLMParaNeighbours[cnt] = affineMergeCtxOppositeLic.altLMParaNeighbours[i];
#endif
#if ENABLE_OBMC
                  affineMergeCtx.obmcFlags[cnt] = affineMergeCtxOppositeLic.obmcFlags[i];
#endif
#if JVET_AL0160_SBSMVP
                  affineMergeCtx.colIdx[cnt] = affineMergeCtxOppositeLic.colIdx[i];
#endif
                  if (affineMergeCtx.numValidMergeCand == pu.mergeIdx)
                  {
                    break;
                  }
                  cnt++;
                  affineMergeCtx.numValidMergeCand++;
#if JVET_AG0276_NLIC && SKIP_ZERO_PAD_CAND
                  affineMergeCtx.numCandToTestEnc++;
#endif
                }
                else
                {
                  continue;
                }
              }
            }
#endif
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
            if (affineMergeCtx.mergeType[pu.mergeIdx] == MergeType::SUBPU_ATMVP
#if JVET_AL0160_SBSMVP
                && affineMergeCtx.colIdx[pu.mergeIdx] >= 0
#endif
#if TODO_sps_config
                && (pu.cu->slice->getCheckLDC() == true || pu.cu->slice->getSPS()->getRefineTmvpCfgIdx() < 2)
#endif
                )
            {
              PU::refineTmvpGetInterMergeSubPuMvpCand(m_pcInterPred, pu, *affineMergeCtx.mrgCtx, decSbTmvpParams, decSbTmvpSubParams
#if JVET_AL0160_SBSMVP
                                        , affineMergeCtx.colIdx[pu.mergeIdx]
#else
                                        , 0
#endif
                                        );
            }
#endif
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
            if (pu.affBMMergeFlag)
            {
              affineMergeCtx.numValidMergeCand = AFFINE_ADAPTIVE_DMVR_MAX_CAND;
              affineMergeCtx.maxNumMergeCand = AFFINE_ADAPTIVE_DMVR_MAX_CAND;
            }
#endif
            pu.interDir = affineMergeCtx.interDirNeighbours[pu.mergeIdx];
            pu.cu->affineType = affineMergeCtx.affineType[pu.mergeIdx];
            pu.cu->bcwIdx = affineMergeCtx.bcwIdx[pu.mergeIdx];
#if INTER_LIC
            pu.cu->licFlag = affineMergeCtx.licFlags[pu.mergeIdx];
#if JVET_AG0276_NLIC
            pu.cu->altLMFlag = affineMergeCtx.altLMFlag[pu.mergeIdx];
            pu.cu->altLMParaUnit = affineMergeCtx.altLMParaNeighbours[pu.mergeIdx];
#endif
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
            affineMergeCtx.setLICParamToPu(pu, pu.mergeIdx, pu.cu->licFlag);
#endif
#endif
            pu.mergeType = affineMergeCtx.mergeType[pu.mergeIdx];
#if ENABLE_OBMC
            pu.cu->obmcFlag = affineMergeCtx.obmcFlags[pu.mergeIdx];
#endif
#if JVET_AL0160_SBSMVP
            pu.colIdx = affineMergeCtx.colIdx[pu.mergeIdx];
#endif
            if (pu.mergeType == MergeType::SUBPU_ATMVP)
            {
              pu.refIdx[0] = affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][0][0].refIdx;
              pu.refIdx[1] = affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][0][1].refIdx;
            }
            else
            {
              for (const auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
              {
                if (pu.cs->slice->getNumRefIdx(l) > 0)
                {
                  auto &mvField = affineMergeCtx.mvFieldNeighbours[pu.mergeIdx];
                  pu.mvpIdx[l] = 0;
                  pu.mvpNum[l] = 0;
                  pu.mvd[l] = Mv();
#if AFFINE_DMVR
                  pu.refIdx[l] = mvField[0][l].refIdx;
                  pu.mvAffi[l][0] = mvField[0][l].mv;
                  pu.mvAffi[l][1] = mvField[1][l].mv;
                  pu.mvAffi[l][2] = mvField[2][l].mv;
#else
                  PU::setAllAffineMvField(pu, mvField, l);
#endif
                }
              }
#if AFFINE_DMVR
              if (pu.cu->cs->sps->getUseDMVR() && !pu.cu->cs->picHeader->getDmvrDisabledFlag())
              {
#if JVET_AG0135_AFFINE_CIIP 
                if (pu.ciipAffine ? PU::checkDMVR4CIIPAffineCondition(*cu.firstPU) : PU::checkDMVR4AffineCondition(*cu.firstPU))
#else
                if (PU::checkDMVR4AffineCondition(*cu.firstPU))
#endif
                {
                  if (!affineMergeCtx.xCheckSimilarMotion(pu.mergeIdx, PU::getBDMVRMvdThreshold(pu))
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
                      || pu.affBMMergeFlag
#endif
                      )
                  {
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
                    Mv refinedMvL0[2][3];
                    Mv refinedMvL1[2][3];
                    AffineModel affTypeL0;
                    AffineModel affTypeL1;
                    if (pu.affBMMergeFlag)
                    {
                      if (PU::checkBDMVR4Affine(pu))
                      {

#if INTER_LIC
                        bool savedLicFlag = pu.cu->licFlag;
                        pu.cu->licFlag = false;
#endif
                        CHECK(pu.affBMDir != 1 && pu.affBMDir != 2, "this is not possible");
                        m_pcInterPred->processBDMVR4AdaptiveAffine(pu, refinedMvL0, refinedMvL1, affTypeL0, affTypeL1);
#if INTER_LIC
                        pu.cu->licFlag = savedLicFlag;
#endif
                        for (int mvpIdx = 0; mvpIdx < 3; mvpIdx++)
                        {
                          pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx] = pu.mvAffi[REF_PIC_LIST_0][mvpIdx];
                          pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx] = pu.mvAffi[REF_PIC_LIST_1][mvpIdx];
                          affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][mvpIdx][REF_PIC_LIST_0].mv = pu.mvAffiRefined[REF_PIC_LIST_0][mvpIdx];
                          affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][mvpIdx][REF_PIC_LIST_1].mv = pu.mvAffiRefined[REF_PIC_LIST_1][mvpIdx];
                        }
                        affineMergeCtx.affineType[pu.mergeIdx] = pu.cu->affineType;
                      }
                    }
                    else
                    {
#endif
#if INTER_LIC
                        bool savedLicFlag = pu.cu->licFlag;
                        pu.cu->licFlag = false;
#endif
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
                        m_pcInterPred->xProcessDMVR4Affine(pu, pu.cs->slice->clpRngs(), pu.mergeIdx);
#else
                        m_pcInterPred->xProcessDMVR4Affine(pu, pu.cs->slice->clpRngs());
#endif
#if INTER_LIC
                        pu.cu->licFlag = savedLicFlag;
#endif
                        affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][0][REF_PIC_LIST_0].mv = pu.mvAffiRefined[REF_PIC_LIST_0][0];
                        affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][1][REF_PIC_LIST_0].mv = pu.mvAffiRefined[REF_PIC_LIST_0][1];
                        affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][2][REF_PIC_LIST_0].mv = pu.mvAffiRefined[REF_PIC_LIST_0][2];
                        affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][0][REF_PIC_LIST_1].mv = pu.mvAffiRefined[REF_PIC_LIST_1][0];
                        affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][1][REF_PIC_LIST_1].mv = pu.mvAffiRefined[REF_PIC_LIST_1][1];
                        affineMergeCtx.mvFieldNeighbours[pu.mergeIdx][2][REF_PIC_LIST_1].mv = pu.mvAffiRefined[REF_PIC_LIST_1][2];
                        affineMergeCtx.affineType[pu.mergeIdx] = pu.cu->affineType;
#if JVET_AD0182_AFFINE_DMVR_PLUS_EXTENSIONS
                    }
#endif
                  }
                }
              }
              if (pu.afMmvdFlag)
              {
                PU::getAfMmvdMvf(pu, affineMergeCtx, affineMergeCtx.mvFieldNeighbours[pu.mergeIdx], pu.mergeIdx, pu.afMmvdStep, pu.afMmvdDir);
              }
              for (const auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
              {
                if (pu.cs->slice->getNumRefIdx(l) > 0)
                {
                  auto &mvField = affineMergeCtx.mvFieldNeighbours[pu.mergeIdx];
                  PU::setAllAffineMvField(pu, mvField, l);
                }
              }
#endif
            }
#if MULTI_PASS_DMVR_EXTENSION
            if (PU::checkDoAffineBdofRefine(pu))
            {
              pu.availableBdofRefinedMv = AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV;
              m_pcInterPred->setDoAffineSubPuBdof(false);
              m_pcInterPred->setBdofSubPuMvBuf(m_mvBufDecAffineBDOF);
            }
#endif
#if JVET_AG0276_NLIC
          }
          if (pu.cu->altLMFlag)
          {
            pu.interDir = AltLmAffMrgCtx.interDirNeighbours[pu.mergeIdx];
            pu.cu->affineType = AltLmAffMrgCtx.affineType[pu.mergeIdx];
            pu.cu->bcwIdx = AltLmAffMrgCtx.bcwIdx[pu.mergeIdx];
#if INTER_LIC
            pu.cu->licFlag = false;
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG && GPM_EXTENSION
            affineMergeCtx.setLICParamToPu(pu, pu.mergeIdx, pu.cu->licFlag);
#endif
#endif
            pu.cu->altLMFlag = true;
            pu.cu->altLMParaUnit = AltLmAffMrgCtx.altLMParaNeighbours[pu.mergeIdx];
            pu.mergeType = MergeType::DEFAULT_N;
#if ENABLE_OBMC
            pu.cu->obmcFlag = AltLmAffMrgCtx.obmcFlags[pu.mergeIdx];
#endif
            for (const auto l : { REF_PIC_LIST_0, REF_PIC_LIST_1 })
            {
              if (pu.cs->slice->getNumRefIdx(l) > 0)
              {
                auto &mvField = AltLmAffMrgCtx.mvFieldNeighbours[pu.mergeIdx];
                pu.mvpIdx[l] = 0;
                pu.mvpNum[l] = 0;
                pu.mvd[l] = Mv();
                PU::setAllAffineMvField(pu, mvField, l);
              }
            }
          }
#endif
          PU::spanMotionInfo(pu, mrgCtx);
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP 
          delete[] decSbTmvpParams;
          delete[] decSbTmvpSubParams;
#endif
        }
        else
        {
          if (CU::isIBC(*pu.cu))
          {
#if JVET_AA0061_IBC_MBVD
            if (pu.ibcMbvdMergeFlag)
            {
              const int mbvdsPerBase = IBC_MBVD_MAX_REFINE_NUM;
              int fPosIBCBaseIdx = pu.ibcMbvdMergeIdx / mbvdsPerBase;
#if JVET_AE0169_BIPREDICTIVE_IBC
              if (pu.interDir == 3)
              {
                fPosIBCBaseIdx = std::max(fPosIBCBaseIdx, (pu.ibcMergeIdx1 >= IBC_MRG_MAX_NUM_CANDS) ? (pu.ibcMergeIdx1 - IBC_MRG_MAX_NUM_CANDS) / mbvdsPerBase : pu.ibcMergeIdx1);
              }
#endif
#if IBC_ARMC_TM
#if JVET_AE0169_BIPREDICTIVE_IBC
              uint8_t interDir = pu.interDir;
#endif
              PU::getIBCMergeCandidates(pu, mrgCtx, IBC_MRG_MAX_NUM_CANDS_MEM - 1);
#if JVET_AC0112_IBC_LIC && !JVET_AA0070_RRIBC
              pu.ibcMbvdMergeFlag = false;
#endif
              m_pcInterPred->adjustIBCMergeCandidates(pu, mrgCtx, 0, IBC_MRG_MAX_NUM_CANDS_MEM);
#if JVET_AC0112_IBC_LIC && !JVET_AA0070_RRIBC
              pu.ibcMbvdMergeFlag = true;
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
              pu.interDir = interDir;
#endif
#else
              PU::getIBCMergeCandidates(pu, mrgCtx, fPosIBCBaseIdx);
#endif

              PU::getIbcMbvdMergeCandidates(pu, mrgCtx, fPosIBCBaseIdx + 1);

              uint32_t ibcMbvdLUT[IBC_MBVD_NUM];
              uint32_t ibcMbvdValidNum[IBC_MBVD_BASE_NUM] = { 0 };
              int      ibcMbvdIdx = pu.ibcMbvdMergeIdx;
#if JVET_AE0169_BIPREDICTIVE_IBC
              int ibcMbvdIdx1 = pu.interDir == 1 ? -1 : pu.ibcMergeIdx1;
              int mask = 1 << (ibcMbvdIdx / mbvdsPerBase);
              if (ibcMbvdIdx1 >= IBC_MRG_MAX_NUM_CANDS)
              {
                mask |= 1 << ((ibcMbvdIdx1 - IBC_MRG_MAX_NUM_CANDS) / mbvdsPerBase);
              }
              m_pcInterPred->sortIbcMergeMbvdCandidates(pu, mrgCtx, ibcMbvdLUT, ibcMbvdValidNum, mask);
              int ibcMbvdIdx1LUT = (ibcMbvdIdx1 < IBC_MRG_MAX_NUM_CANDS) ? -1 : ibcMbvdLUT[ibcMbvdIdx1 - IBC_MRG_MAX_NUM_CANDS];
              bool mbvdCandMisAlign = mrgCtx.setIbcMbvdMergeCandiInfo(pu, ibcMbvdIdx, ibcMbvdLUT[ibcMbvdIdx], ibcMbvdIdx1, ibcMbvdIdx1LUT);
#else
              m_pcInterPred->sortIbcMergeMbvdCandidates(pu, mrgCtx, ibcMbvdLUT, ibcMbvdValidNum, ibcMbvdIdx);
              bool mbvdCandMisAlign = mrgCtx.setIbcMbvdMergeCandiInfo(pu, ibcMbvdIdx, ibcMbvdLUT[ibcMbvdIdx]);
#endif
              CHECK(mbvdCandMisAlign, "MBVD candidate is invalid");
            }
            else
            {
#endif
#if IBC_ARMC_TM
            uint8_t mrgCandIdx = pu.mergeIdx;
            PU::getIBCMergeCandidates(pu, mrgCtx, IBC_MRG_MAX_NUM_CANDS_MEM - 1);
            m_pcInterPred->adjustIBCMergeCandidates(pu, mrgCtx, 0, IBC_MRG_MAX_NUM_CANDS_MEM);
            pu.mergeIdx = mrgCandIdx;
#if JVET_AE0169_BIPREDICTIVE_IBC
            pu.interDir = pu.ibcMergeIdx1 != MAX_INT ? 3 : pu.interDir;
#endif
#if JVET_AC0112_IBC_GPM
            if (pu.ibcGpmFlag
#if JVET_AE0169_BIPREDICTIVE_IBC
              || pu.interDir == 3
#endif
              )
            {
#if JVET_AA0070_RRIBC
              m_pcInterPred->adjustIbcMergeRribcCand(pu, mrgCtx, 0, mrgCtx.numValidMergeCand);
              pu.mergeIdx = mrgCandIdx;
#endif
              m_ibcMrgCtx = mrgCtx;
            }
#endif
#else
#if JVET_AC0112_IBC_GPM
            auto mrgCandIdx = pu.mergeIdx;
            if (pu.ibcGpmFlag)
            {
              PU::getIBCMergeCandidates(pu, mrgCtx, pu.cs->sps->getMaxNumIBCMergeCand());
            }
            else
            {
#endif
              PU::getIBCMergeCandidates(pu, mrgCtx,
#if JVET_AE0169_BIPREDICTIVE_IBC
                pu.interDir == 3 ? pu.ibcMergeIdx1 :
#endif
                pu.mergeIdx
              );
#if JVET_AC0112_IBC_GPM
            }
#if JVET_AA0070_RRIBC
            if (pu.ibcGpmFlag)
            {
              m_pcInterPred->adjustIbcMergeRribcCand(pu, mrgCtx, 0, mrgCtx.numValidMergeCand);
            }
#endif
            pu.mergeIdx = mrgCandIdx;
            m_ibcMrgCtx = mrgCtx;
#endif
#endif
#if JVET_AA0061_IBC_MBVD
            }
#endif
          }
#if ADAPT_DMVR
          else if (pu.bmMergeFlag)
          {
            uint8_t mergeIdx = pu.bmDir == 2 ? pu.mergeIdx - BM_MRG_MAX_NUM_CANDS : pu.mergeIdx;
            PU::getInterBMCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                m_pcInterPred,
#endif
                pu, mrgCtx, mergeIdx);
          }
#endif
          else
          {
#if JVET_AG0276_NLIC
            if (pu.cu->altLMFlag)
            {
              if (!pu.mergeOppositeLic)
              {
                PU::getAltMergeCandidates(pu, AltLmMrgCtx);
              }
              else
              {
                PU::getAltBRMergeCandidates(pu, AltLmMrgCtx);
              }
              mrgCtx.interDirNeighbours[pu.mergeIdx] = AltLmMrgCtx.interDirNeighbours[pu.mergeIdx];
              mrgCtx.mvFieldNeighbours[pu.mergeIdx][0].setMvField(AltLmMrgCtx.mvFieldNeighbours[pu.mergeIdx][0].mv, AltLmMrgCtx.mvFieldNeighbours[pu.mergeIdx][0].refIdx);
              mrgCtx.mvFieldNeighbours[pu.mergeIdx][1].setMvField(AltLmMrgCtx.mvFieldNeighbours[pu.mergeIdx][1].mv, AltLmMrgCtx.mvFieldNeighbours[pu.mergeIdx][1].refIdx);
              mrgCtx.useAltHpelIf[pu.mergeIdx] = AltLmMrgCtx.useAltHpelIf[pu.mergeIdx];
              mrgCtx.bcwIdx[pu.mergeIdx] = AltLmMrgCtx.bcwIdx[pu.mergeIdx];
              mrgCtx.licFlags[pu.mergeIdx] = false;
              mrgCtx.altLMFlag[pu.mergeIdx] = true;
              mrgCtx.altLMParaNeighbours[pu.mergeIdx] = AltLmMrgCtx.altLMParaNeighbours[pu.mergeIdx];
#if JVET_AH0314_LIC_INHERITANCE_FOR_MRG
              mrgCtx.licInheritPara[pu.mergeIdx] = false;
#endif
            }
            else
            {
#endif
              PU::getInterMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                  m_pcInterPred,
#endif
                  pu, mrgCtx, 0, pu.mergeIdx);
#if INTER_LIC
              if (pu.mergeOppositeLic)
              {
#if JVET_AG0276_NLIC
                mrgCtx.swapLICFlag(NOT_VALID);
#else
                mrgCtx.swapLICFlag(pu.mergeIdx + 1);
#endif
              }
#endif
#if JVET_AG0276_NLIC
            }
#endif
          }
#if JVET_AA0061_IBC_MBVD
          if (!pu.ibcMbvdMergeFlag)
          {
#endif
          mrgCtx.setMergeInfo(pu, pu.mergeIdx);
#if JVET_AE0169_BIPREDICTIVE_IBC
          if (CU::isIBC(*pu.cu) && pu.ibcMergeIdx1 != MAX_INT)
          {
            mrgCtx.setIbcL1Info(pu, pu.ibcMergeIdx1);
          }
#endif
#if JVET_AA0061_IBC_MBVD
          }
#endif
#if MULTI_PASS_DMVR
          if (PU::checkBDMVRCondition(pu))
          {
            m_pcInterPred->setBdmvrSubPuMvBuf(m_mvBufBDMVR[0], m_mvBufBDMVR[1]);
            pu.bdmvrRefine = true;
            CHECK(mrgCtx.numValidMergeCand <= 0, "this is not possible");
            if (
#if ADAPT_DMVR
                !pu.bmMergeFlag &&
#endif
                mrgCtx.xCheckSimilarMotion(pu.mergeIdx, PU::getBDMVRMvdThreshold(pu)))
            {
              // span motion to subPU
              for (int subPuIdx = 0; subPuIdx < MAX_NUM_SUBCU_DMVR; subPuIdx++)
              {
                m_mvBufBDMVR[0][subPuIdx] = pu.mv[0];
                m_mvBufBDMVR[1][subPuIdx] = pu.mv[1];
              }
            }
            else
            {
#if JVET_AI0185_ADAPTIVE_COST_IN_MERGE_MODE
              pu.bdmvrRefine = m_pcInterPred->processBDMVR(pu
#if ADAPT_DMVR_FAST_TERMINATE
                  , false, nullptr, nullptr
#endif
                  , pu.mergeIdx);
#else
              pu.bdmvrRefine = m_pcInterPred->processBDMVR(pu);
#endif
            }
          }
#endif
          PU::spanMotionInfo(pu, mrgCtx);
        }
      }

#if MULTI_HYP_PRED
      // put saved additional hypotheseis to the end
      CHECK(pu.numAddHyps != (int)pu.addHypData.size(), "this is not possible to have unmatched hypothesis number");
      pu.addHypData.insert(pu.addHypData.end(), std::make_move_iterator(addHypData.begin()), std::make_move_iterator(addHypData.end()));
      pu.numSignalledHyps = (int)addHypData.size();
      pu.numAddHyps = (int)pu.addHypData.size();
#endif
    }
    else
    {
#if ENABLE_AMVP_INFO_CACHE
#if REUSE_CU_RESULTS
    if (!cu.cs->pcv->isEncoder)
#endif
    {
      EncAmvpBuf::clearAll();
      EncAmvpBufAff::clearAll();
    }
#endif
    if (cu.imv && !pu.cu->affine
#if JVET_AG0098_AMVP_WITH_SBTMVP
        && !pu.amvpSbTmvpFlag
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC || JVET_AC0104_IBC_BVD_PREDICTION
        && !CU::isIBC(*pu.cu)
#endif
#if REUSE_CU_RESULTS
        && !cu.cs->pcv->isEncoder
#endif
        )
      {
        PU::applyImv(pu, mrgCtx, m_pcInterPred);
      }
      else
      {
#if AMVP_MERGE_MODE
        if ((pu.amvpMergeModeFlag[REF_PIC_LIST_0] || pu.amvpMergeModeFlag[REF_PIC_LIST_1])
#if REUSE_CU_RESULTS
          && !cu.cs->pcv->isEncoder
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
          && !CU::isIBC(cu)
#endif
          )
        {
          CHECK(pu.interDir != 3, "this is not possible");
          const RefPicList refListMerge = pu.amvpMergeModeFlag[REF_PIC_LIST_0] ? REF_PIC_LIST_0 : REF_PIC_LIST_1;
          const RefPicList refListAmvp = RefPicList(1 - refListMerge);
          int orgRefIdxAMVP = pu.refIdx[refListAmvp];
          int orgInterDir = pu.interDir;
          int orgMvpIdxL0 = pu.mvpIdx[REF_PIC_LIST_0];
          int orgMvpIdxL1 = pu.mvpIdx[REF_PIC_LIST_1];
          Mv orgMvd0 = pu.mvd[0];
          Mv orgMvd1 = pu.mvd[1];
          // this part is to derive the merge info
#if INTER_LIC
          m_pcInterPred->getAmvpMergeModeMergeList(pu, mvField_amList_dec, m_licAmListDec, orgRefIdxAMVP);
          const int mvFieldMergeIdx = orgRefIdxAMVP * AMVP_MAX_NUM_CANDS_MEM + (pu.amvpMergeModeFlag[REF_PIC_LIST_0] ? orgMvpIdxL1 : orgMvpIdxL0);
          const int mvFieldAmvpIdx = MAX_NUM_AMVP_CANDS_MAX_REF + mvFieldMergeIdx;
          CHECK(m_licAmListDec[mvFieldMergeIdx] != m_licAmListDec[mvFieldAmvpIdx], "inconsistent LIC value");
          pu.cu->licFlag = m_licAmListDec[mvFieldMergeIdx];
#else
          m_pcInterPred->getAmvpMergeModeMergeList(pu, mvField_amList_dec, orgRefIdxAMVP);
#endif
          // if there was set PU merge info, restore the AMVP information
          pu.mvpIdx[REF_PIC_LIST_0] = orgMvpIdxL0;
          pu.mvpIdx[REF_PIC_LIST_1] = orgMvpIdxL1;
          pu.interDir = orgInterDir;
          pu.mergeFlag = false;
          pu.mvd[0] = orgMvd0;
          pu.mvd[1] = orgMvd1;
          pu.refIdx[refListAmvp] = orgRefIdxAMVP;
        }
#endif
        if (pu.cu->affine)
        {
          for (uint32_t uiRefListIdx = 0; uiRefListIdx < 2; uiRefListIdx++)
          {
            RefPicList eRefList = RefPicList(uiRefListIdx);
            if (pu.cs->slice->getNumRefIdx(eRefList) > 0 && (pu.interDir & (1 << uiRefListIdx)))
            {
              AffineAMVPInfo affineAMVPInfo;
              PU::fillAffineMvpCand(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                  m_pcInterPred,
#endif
                  pu, eRefList, pu.refIdx[eRefList], affineAMVPInfo);

              const unsigned mvpIdx = pu.mvpIdx[eRefList];

              pu.mvpNum[eRefList] = affineAMVPInfo.numCand;

              //    Mv mv[3];
              CHECK(pu.refIdx[eRefList] < 0, "Unexpected negative refIdx.");
              if (!cu.cs->pcv->isEncoder)
              {
                for (int i = 0; i < cu.getNumAffineMvs(); i++)
                {
                  pu.mvdAffi[eRefList][i].changeAffinePrecAmvr2Internal(pu.cu->imv);
                }
              }

              Mv mvLT = affineAMVPInfo.mvCandLT[mvpIdx] + pu.mvdAffi[eRefList][0];
              Mv mvRT = affineAMVPInfo.mvCandRT[mvpIdx] + pu.mvdAffi[eRefList][1];
              mvRT += pu.mvdAffi[eRefList][0];

              Mv mvLB;
              if (cu.affineType == AffineModel::_6_PARAMS)
              {
                mvLB = affineAMVPInfo.mvCandLB[mvpIdx] + pu.mvdAffi[eRefList][2];
                mvLB += pu.mvdAffi[eRefList][0];
              }
              PU::setAllAffineMv(pu, mvLT, mvRT, mvLB, eRefList, true);
            }
          }
        }
#if JVET_AE0169_BIPREDICTIVE_IBC
        else if (CU::isIBC(*pu.cu))
#else
        else if (CU::isIBC(*pu.cu) && pu.interDir == 1)
#endif
        {
          AMVPInfo amvpInfo;
          PU::fillIBCMvpCand(pu, amvpInfo
#if JVET_AE0169_BIPREDICTIVE_IBC
                           , &mrgCtx
#endif
          );
#if JVET_AE0169_BIPREDICTIVE_IBC
          if (pu.amvpMergeModeFlag[REF_PIC_LIST_1])
          {
            uint8_t imv = pu.cu->imv;
            pu.cu->imv = 0;
            pu.mergeFlag = false;
            PU::getIBCMergeCandidates(pu, mrgCtx, NOT_VALID);
            uint8_t mergeIdx = pu.mergeIdx;
            pu.cu->imv = imv;
            pu.mergeFlag = false;
            pu.mergeIdx = mergeIdx;
          }
#endif
          pu.mvpNum[REF_PIC_LIST_0] = amvpInfo.numCand;
          Mv &mvd = pu.mvd[REF_PIC_LIST_0];
          if (!cu.cs->pcv->isEncoder)
          {
            mvd.changeIbcPrecAmvr2Internal(pu.cu->imv);
          }
#if JVET_AC0104_IBC_BVD_PREDICTION
          if (pu.isBvdPredApplicable() && mvd.isMvdPredApplicable())
          {
#if JVET_AA0070_RRIBC
            Mv cMvPred = amvpInfo.mvCand[pu.mvpIdx[REF_PIC_LIST_0]];
            cMvPred.regulateMv(pu.getBvType());
#else
            const auto cMvPred = amvpInfo.mvCand[pu.mvpIdx[REF_PIC_LIST_0]];
#endif
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            pu.bvdSuffixInfo.isFracBvEnabled = pu.cs->sps->getIBCFracFlag();
#endif
            pu.bvdSuffixInfo.initPrefixes(mvd, pu.cu->imv, true);
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS
            static std::vector<Mv> cMvdDerivedVec;
            cMvdDerivedVec.resize(0);
#else
            std::vector<Mv> cMvdDerivedVec;
#endif
            m_pcInterPred->deriveBvdSignIBC(cMvPred, mvd, pu, cMvdDerivedVec, pu.cu->imv);
            CHECK(pu.mvsdIdx[REF_PIC_LIST_0] >= cMvdDerivedVec.size(), "pu.mvsdIdx[REF_PIC_LIST_0] out of range");
            int mvsdIdx = pu.mvsdIdx[REF_PIC_LIST_0];
            mvd = m_pcInterPred->deriveMVDFromMVSDIdxTransIBC(mvsdIdx, cMvdDerivedVec, pu.bvdSuffixInfo);
            m_pcInterPred->applyOffsets(mvd, cMvdDerivedVec, pu.bvdSuffixInfo, pu.cu->imv);
            CHECK(mvd == Mv(0, 0), " zero MVD!");
          }
#endif
          if (pu.cs->sps->getMaxNumIBCMergeCand() == 1)
          {
            CHECK(pu.mvpIdx[REF_PIC_LIST_0], "mvpIdx for IBC mode should be 0");
          }
          pu.mv[REF_PIC_LIST_0] = amvpInfo.mvCand[pu.mvpIdx[REF_PIC_LIST_0]] + mvd;
          pu.mv[REF_PIC_LIST_0].foldToStorageBitDepth();
#if JVET_AD0208_IBC_ADAPT_FOR_CAM_CAPTURED_CONTENTS && JVET_AA0070_RRIBC
          pu.mv[REF_PIC_LIST_0].regulateMv(pu.getBvType());
#else
#if JVET_AA0070_RRIBC
          if (pu.cu->rribcFlipType == 1)
          {
            pu.mv[REF_PIC_LIST_0].setVer(0);
          }
          else if (pu.cu->rribcFlipType == 2)
          {
            pu.mv[REF_PIC_LIST_0].setHor(0);
          }
#endif
#endif
#if JVET_AG0151_INTRA_TMP_MERGE_MODE
          pu.bv = pu.mv[0];
          pu.bv.changePrecision(MvPrecision::INTERNAL, MvPrecision::ONE);
#endif
#if JVET_AE0169_BIPREDICTIVE_IBC
          if (pu.amvpMergeModeFlag[REF_PIC_LIST_1])
          {
            mrgCtx.setIbcL1Info(pu, pu.mergeIdx);
          }
#endif
        }
        else
        {
          for (uint32_t uiRefListIdx = 0; uiRefListIdx < 2; uiRefListIdx++)
          {
            RefPicList eRefList = RefPicList(uiRefListIdx);
            if ((pu.cs->slice->getNumRefIdx(eRefList) > 0 || (eRefList == REF_PIC_LIST_0 && CU::isIBC(*pu.cu))) && (pu.interDir & (1 << uiRefListIdx)))
            {
              AMVPInfo amvpInfo;
#if AMVP_MERGE_MODE
              if (pu.amvpMergeModeFlag[eRefList] == true)
              {
#if REUSE_CU_RESULTS
                if (!cu.cs->pcv->isEncoder)
                {
#endif
                  const int mvFieldMergeIdx = pu.refIdx[1 - eRefList] * AMVP_MAX_NUM_CANDS_MEM + pu.mvpIdx[1 - eRefList];
                  pu.mv[eRefList] = mvField_amList_dec[mvFieldMergeIdx].mv;
                  pu.refIdx[eRefList] = mvField_amList_dec[mvFieldMergeIdx].refIdx;
#if REUSE_CU_RESULTS
                }
#endif
              }
              else
              {

                if (pu.amvpMergeModeFlag[1 - eRefList] == true)
                {
                  amvpInfo.numCand = AMVP_MAX_NUM_CANDS;
                  amvpInfo.numCand += 1;
#if REUSE_CU_RESULTS
                  if (cu.cs->pcv->isEncoder)
                  {
                    amvpInfo.mvCand[pu.mvpIdx[eRefList]] = pu.mv[eRefList] - pu.mvd[eRefList];
                  }
                  else
#endif
                  {
                    const int mvFieldAmvpIdx = MAX_NUM_AMVP_CANDS_MAX_REF + pu.refIdx[eRefList] * AMVP_MAX_NUM_CANDS_MEM + pu.mvpIdx[eRefList];
                    amvpInfo.mvCand[pu.mvpIdx[eRefList]] = mvField_amList_dec[mvFieldAmvpIdx].mv;
                  }
                }
                else
#endif
                PU::fillMvpCand(pu, eRefList, pu.refIdx[eRefList], amvpInfo
#if ENABLE_AMVP_INFO_CACHE || JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                              , m_pcInterPred
#endif
                );
                pu.mvpNum[eRefList] = amvpInfo.numCand;
                if (!cu.cs->pcv->isEncoder)
                {
#if JVET_AG0098_AMVP_WITH_SBTMVP 
                  if (pu.amvpSbTmvpFlag)
                  {
                    if (pu.amvpSbTmvpMvdIdx >= 0)
                    {
                      int tempDir = pu.amvpSbTmvpMvdIdx % AMVP_SBTMVP_NUM_DIR;
                      int tempOffset = pu.amvpSbTmvpMvdIdx / AMVP_SBTMVP_NUM_DIR;
                      int mvdDirOffset = ((tempOffset % 2) == 0) ? 0 : AMVP_SBTMVP_NUM_DIR;
                      if (pu.cu->imv)
                      {
                        mvdDirOffset = ((tempOffset % 2) == 1) ? 0 : AMVP_SBTMVP_NUM_DIR;
                        tempOffset += AMVP_SBTMVP_NUM_OFFSET;
                      }
                      int dirX = g_amvpSbTmvp_mvd_dir[0][tempDir + mvdDirOffset];
                      int dirY = g_amvpSbTmvp_mvd_dir[1][tempDir + mvdDirOffset];
                      int step = g_amvpSbTmvp_mvd_offset[tempOffset];
                      pu.mvd[uiRefListIdx].set(dirX * step, dirY * step);
                      pu.mvd[uiRefListIdx].changeTransPrecAmvr2Internal(IMV_FPEL);
                    }
                  }
                  else
                  {
                    pu.mvd[uiRefListIdx].changeTransPrecAmvr2Internal(pu.cu->imv);
                  }
#else
                  pu.mvd[eRefList].changeTransPrecAmvr2Internal(pu.cu->imv);
#endif
                }
                pu.mv[eRefList] = amvpInfo.mvCand[pu.mvpIdx[eRefList]] + pu.mvd[eRefList];
                pu.mv[eRefList].foldToStorageBitDepth();
#if AMVP_MERGE_MODE
              }
#endif
            }
          }
#if AMVP_MERGE_MODE && MULTI_PASS_DMVR
          if ((pu.amvpMergeModeFlag[0] || pu.amvpMergeModeFlag[1]) && PU::checkBDMVRCondition(pu))
          {
            m_pcInterPred->setBdmvrSubPuMvBuf(m_mvBufBDMVR[0], m_mvBufBDMVR[1]);
            pu.bdmvrRefine = true;
            // span motion to subPU
            for (int subPuIdx = 0; subPuIdx < MAX_NUM_SUBCU_DMVR; subPuIdx++)
            {
              m_mvBufBDMVR[0][subPuIdx] = pu.mv[0];
              m_mvBufBDMVR[1][subPuIdx] = pu.mv[1];
            }
          }
#endif
#if JVET_AG0098_AMVP_WITH_SBTMVP
          if (pu.amvpSbTmvpFlag)
          {
            if (mrgCtx.subPuMvpMiBuf.area() == 0 || !mrgCtx.subPuMvpMiBuf.buf)
            {
              Size bufSize = g_miScaling.scale(pu.lumaSize());
              mrgCtx.subPuMvpMiBuf = MotionBuf(m_SubPuDecMiBuf, bufSize);
            }
#if JVET_AL0160_SBSMVP
            if (pu.cs->sps->getSpatialMVPEnabledFlag())
            {
              Size bufSize = g_miScaling.scale(pu.lumaSize());
              for (int i = 0; i < NUM_SUB_SMVP; i++)
              {
                if (mrgCtx.subSpatialPuMvpMiBuf[i].area() == 0 || !mrgCtx.subSpatialPuMvpMiBuf[i].buf)
                {
                  mrgCtx.subSpatialPuMvpMiBuf[i] = MotionBuf(m_subSpatialPuDecMiBuf[i], bufSize);
                }
              }
            }
#endif
            PU::getAmvpSbTmvp(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                m_pcInterPred,
#endif
                pu, mrgCtx, pu.interDir == 1 ? pu.mv[0] : pu.mv[1]);
#if MULTI_PASS_DMVR_EXTENSION
            if (PU::checkDoAffineBdofRefine(pu))
            {
              pu.availableBdofRefinedMv = AFFINE_SUBPU_BDOF_APPLY_AND_STORE_MV;
              m_pcInterPred->setDoAffineSubPuBdof(false);
              m_pcInterPred->setBdofSubPuMvBuf(m_mvBufDecAffineBDOF);
              const int affineSubPuIdxInc = AFFINE_SUBPU_STRIDE - (pu.lwidth() >> AFFINE_SUBPU_DIM_LOG2);
              int affineSubPuIdx = 0;
              for (int h = 0; h < pu.Y().height; h += AFFINE_SUBPU_DIM)
              {
                for (int w = 0; w < pu.Y().width; w += AFFINE_SUBPU_DIM)
                {
                  m_mvBufDecAffineBDOF[affineSubPuIdx].setZero();
                  affineSubPuIdx++;
                }
                affineSubPuIdx += affineSubPuIdxInc;
              }
            }
#endif
          }
#endif
        }
        PU::spanMotionInfo( pu, mrgCtx );
      }
    }
    if( !cu.geoFlag )
    {
      if( g_mctsDecCheckEnabled && !MCTSHelper::checkMvBufferForMCTSConstraint( pu, true ) )
      {
        printf( "DECODER: pu motion vector across tile boundaries (%d,%d,%d,%d)\n", pu.lx(), pu.ly(), pu.lwidth(), pu.lheight() );
      }
    }
    if (CU::isIBC(cu))
    {
      const int cuPelX = pu.Y().x;
      const int cuPelY = pu.Y().y;
      int roiWidth = pu.lwidth();
      int roiHeight = pu.lheight();
      const unsigned int  lcuWidth = pu.cs->slice->getSPS()->getMaxCUWidth();
      int xPred = pu.mv[0].getHor() >> MV_FRACTIONAL_BITS_INTERNAL;
      int yPred = pu.mv[0].getVer() >> MV_FRACTIONAL_BITS_INTERNAL;
      CHECK(!m_pcInterPred->isLumaBvValid(lcuWidth, cuPelX, cuPelY, roiWidth, roiHeight, xPred, yPred), "invalid block vector for IBC detected.");
#if JVET_AE0169_BIPREDICTIVE_IBC
      if (pu.interDir == 3)
      {
        int xPred = pu.mv[1].getHor() >> MV_FRACTIONAL_BITS_INTERNAL;
        int yPred = pu.mv[1].getVer() >> MV_FRACTIONAL_BITS_INTERNAL;
        CHECK(!m_pcInterPred->isLumaBvValid(lcuWidth, cuPelX, cuPelY, roiWidth, roiHeight, xPred, yPred), "invalid second block vector for bi-prediciton IBC detected.");
      }
#endif
    }
#if MULTI_HYP_PRED
#if REUSE_CU_RESULTS
    if (!pu.cu->cs->pcv->isEncoder && CU::isInter(cu)) {
#endif
      bool derivedMrgList = false;
      for (int i = pu.numAddHyps - pu.numSignalledHyps; i < pu.numAddHyps; ++i)
      {
        auto& mhData = pu.addHypData[i];
#if INTER_LIC
        mhData.licFlag = pu.cu->licFlag;
#endif
        mhData.imv = pu.cu->imv;
        if (mhData.isMrg)
        {
          if (!derivedMrgList)
          {
            PU::getGeoMergeCandidates(
#if JVET_AL0214_MV_REFINEMENT_FOR_TMVP
                nullptr,
#endif
                pu, m_geoMrgCtx
            );
            derivedMrgList = true;

          }
          mhData.refList = m_geoMrgCtx.interDirNeighbours[mhData.mrgIdx] - 1; 
          CHECK(mhData.refList != 0 && mhData.refList != 1, "");
          mhData.refIdx = m_geoMrgCtx.mvFieldNeighbours[mhData.mrgIdx][mhData.refList].refIdx;
          mhData.mv = m_geoMrgCtx.mvFieldNeighbours[mhData.mrgIdx][mhData.refList].mv;
          mhData.mv.clipToStorageBitDepth();
          mhData.imv = m_geoMrgCtx.useAltHpelIf[mhData.mrgIdx] ? IMV_HPEL : 0;
        }
        else
        {
          if (pu.cu->affine)
          {
            mhData.mvd.changeAffinePrecAmvr2Internal(pu.cu->imv);
          }
          else
          {
            mhData.mvd.changeTransPrecAmvr2Internal(pu.cu->imv);
          }
          const Mv mvp = PU::getMultiHypMVP(pu, mhData);//2644,-36
          mhData.mv = mvp + mhData.mvd;
          mhData.mv.clipToStorageBitDepth();
        }
      }
    }
#endif
  }
}


//! \}
