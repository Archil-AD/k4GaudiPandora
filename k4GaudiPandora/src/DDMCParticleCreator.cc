/*
 * Copyright (c) 2020-2024 Key4hep-Project.
 *
 * This file is part of Key4hep.
 * See https://key4hep.github.io/key4hep-doc/ for further info.
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "DDMCParticleCreator.h"

#include <Api/PandoraApi.h>
#include <Objects/Helix.h>

#include <edm4hep/CaloHitContribution.h>
#include <edm4hep/CalorimeterHit.h>
#include <edm4hep/MCParticle.h>
#include <edm4hep/SimCalorimeterHit.h>
#include <edm4hep/Track.h>
#include <edm4hep/TrackState.h>

#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

// forward declarations. See in DDPandoraPFANewProcessor.cc
double getFieldFromCompact();

DDMCParticleCreator::DDMCParticleCreator(const Settings& settings, pandora::Pandora& pandora,
                                         const Gaudi::Algorithm* algorithm)
    : m_settings(settings), m_pandora(pandora), m_bField(getFieldFromCompact()), m_algorithm(*algorithm) {}

//------------------------------------------------------------------------------------------------------------------------------------------

std::uint64_t DDMCParticleCreator::objectKey(const podio::ObjectID& id) {
  return (static_cast<std::uint64_t>(id.collectionID) << 32) | static_cast<std::uint32_t>(id.index);
}

//------------------------------------------------------------------------------------------------------------------------------------------

const edm4hep::MCParticle* DDMCParticleCreator::findMCParticle(const edm4hep::MCParticle& mcParticle) const {
  if (!mcParticle.isAvailable())
    return nullptr;

  const auto iter = m_mcParticleMap.find(objectKey(mcParticle.getObjectID()));
  return (m_mcParticleMap.end() != iter) ? iter->second : nullptr;
}

//------------------------------------------------------------------------------------------------------------------------------------------

void DDMCParticleCreator::Reset() const { m_mcParticleMap.clear(); }

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode DDMCParticleCreator::CreateMCParticles(const std::vector<edm4hep::MCParticle>& mcParticles) const {
  m_mcParticleMap.clear();
  m_mcParticleMap.reserve(mcParticles.size());

  // First pass: register the address pandora will know each MCParticle by
  for (const auto& mcParticle : mcParticles) {
    m_mcParticleMap.emplace(objectKey(mcParticle.getObjectID()), &mcParticle);
  }

  for (const auto& mcParticle : mcParticles) {
    try {
      PandoraApi::MCParticle::Parameters mcParticleParameters;
      mcParticleParameters.m_energy = mcParticle.getEnergy();
      mcParticleParameters.m_particleId = mcParticle.getPDG();
      mcParticleParameters.m_mcParticleType = pandora::MC_3D;
      mcParticleParameters.m_pParentAddress = &mcParticle;
      mcParticleParameters.m_momentum =
          pandora::CartesianVector(mcParticle.getMomentum().x, mcParticle.getMomentum().y, mcParticle.getMomentum().z);
      mcParticleParameters.m_vertex =
          pandora::CartesianVector(mcParticle.getVertex().x, mcParticle.getVertex().y, mcParticle.getVertex().z);
      mcParticleParameters.m_endpoint =
          pandora::CartesianVector(mcParticle.getEndpoint().x, mcParticle.getEndpoint().y, mcParticle.getEndpoint().z);

      m_algorithm.debug() << "DDMCParticleCreator: PDG = " << mcParticle.getPDG() << ", E = " << mcParticle.getEnergy()
                          << endmsg;

      PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                              PandoraApi::MCParticle::Create(m_pandora, mcParticleParameters))

      // Create parent-daughter relationships. The daughter handles returned by getDaughters() are not the objects
      // pandora knows, so translate them to the registered addresses.
      for (const auto& daughter : mcParticle.getDaughters()) {
        const edm4hep::MCParticle* pDaughter = this->findMCParticle(daughter);

        if (nullptr == pDaughter) {
          m_algorithm.debug() << "Daughter of MCParticle (PDG " << mcParticle.getPDG()
                              << ") is not in the input MCParticle collections" << endmsg;
          continue;
        }

        PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                                PandoraApi::SetMCParentDaughterRelationship(m_pandora, &mcParticle, pDaughter))
      }
    } catch (const pandora::StatusCodeException& statusCodeException) {
      m_algorithm.error() << "Failed to extract MCParticle: " << statusCodeException.ToString() << endmsg;
    } catch (const std::exception& exception) {
      m_algorithm.warning() << "Failed to extract MCParticle: " << exception.what() << endmsg;
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode
DDMCParticleCreator::CreateTrackToMCParticleRelationships(const TrackMCLinkCollectionVector& trackRelCollections,
                                                          const TrackVector& trackVector) const {
  for (const auto* trackRelCollection : trackRelCollections) {
    // Gather the MCParticles linked to each track, in a single pass over the link collection
    std::unordered_map<std::uint64_t, std::vector<const edm4hep::MCParticle*>> trackToMCParticles;

    for (const auto& trackMCRel : *trackRelCollection) {
      const auto track = trackMCRel.get<edm4hep::Track>();
      if (!track.isAvailable())
        continue;

      const edm4hep::MCParticle* pMCParticle = this->findMCParticle(trackMCRel.get<edm4hep::MCParticle>());
      if (nullptr == pMCParticle)
        continue;

      trackToMCParticles[objectKey(track.getObjectID())].push_back(pMCParticle);
    }

    for (const auto& track : trackVector) {
      try {
        const auto iter = trackToMCParticles.find(objectKey(track.getObjectID()));
        if (trackToMCParticles.end() == iter)
          continue;

        const auto trackStates = track.getTrackStates();
        if (trackStates.empty())
          continue;

        // Get reconstructed momentum at dca
        edm4hep::TrackState trackState = trackStates[0];
        for (const auto& state : trackStates) {
          if (edm4hep::TrackState::AtIP == state.location) {
            trackState = state;
            break;
          }
        }

        const pandora::Helix helixFit(trackState.phi, trackState.D0, trackState.Z0, trackState.omega,
                                      trackState.tanLambda, m_bField);
        const float recoMomentum = helixFit.GetMomentum().GetMagnitude();
        m_algorithm.debug() << "Momentum of track at dca: " << recoMomentum << endmsg;

        // Use momentum magnitude to identify best mc particle
        const edm4hep::MCParticle* pBestMCParticle = nullptr;
        float bestDeltaMomentum = std::numeric_limits<float>::max();

        for (const auto* pMCParticle : iter->second) {
          const auto& momentum = pMCParticle->getMomentum();
          const float trueMomentum = pandora::CartesianVector(momentum.x, momentum.y, momentum.z).GetMagnitude();
          const float deltaMomentum = std::fabs(recoMomentum - trueMomentum);

          if (deltaMomentum < bestDeltaMomentum) {
            pBestMCParticle = pMCParticle;
            bestDeltaMomentum = deltaMomentum;
          }
        }

        if (nullptr == pBestMCParticle) {
          m_algorithm.debug() << "No match found" << endmsg;
          continue;
        }

        m_algorithm.debug() << "Best match found: PDG = " << pBestMCParticle->getPDG() << endmsg;

        PANDORA_THROW_RESULT_IF(pandora::STATUS_CODE_SUCCESS, !=,
                                PandoraApi::SetTrackToMCParticleRelationship(m_pandora, &track, pBestMCParticle))
      } catch (const pandora::StatusCodeException& statusCodeException) {
        m_algorithm.error() << "Failed to extract track to mc particle relationship: " << statusCodeException.ToString()
                            << endmsg;
      } catch (const std::exception& exception) {
        m_algorithm.warning() << "Failed to extract track to mc particle relationship: " << exception.what() << endmsg;
      }
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

pandora::StatusCode DDMCParticleCreator::CreateCaloHitToMCParticleRelationships(
    const CaloHitSimCaloHitLinkCollectionVector& caloRelCollections, const CaloHitPtrVector& calorimeterHits) const {
  // Map each calorimeter hit to the address that was given to pandora
  std::unordered_map<std::uint64_t, const edm4hep::CalorimeterHit*> caloHitMap;
  caloHitMap.reserve(calorimeterHits.size());
  for (const auto* pCaloHit : calorimeterHits) {
    caloHitMap.emplace(objectKey(pCaloHit->getObjectID()), pCaloHit);
  }

  // Sum the energy deposited by each MCParticle in each hit, over all SimCalorimeterHits linked to that hit
  using MCParticleToEnergyWeightMap = std::map<const edm4hep::MCParticle*, float>;
  std::map<const edm4hep::CalorimeterHit*, MCParticleToEnergyWeightMap> caloHitToEnergyWeightMap;

  for (const auto* hitRelCollection : caloRelCollections) {
    for (const auto& caloHitLink : *hitRelCollection) {
      try {
        const auto caloHit = caloHitLink.get<edm4hep::CalorimeterHit>();
        if (!caloHit.isAvailable())
          continue;

        const auto hitIter = caloHitMap.find(objectKey(caloHit.getObjectID()));
        if (caloHitMap.end() == hitIter)
          continue;

        const auto simHit = caloHitLink.get<edm4hep::SimCalorimeterHit>();
        if (!simHit.isAvailable())
          continue;

        MCParticleToEnergyWeightMap& mcParticleToEnergyWeightMap = caloHitToEnergyWeightMap[hitIter->second];

        for (const auto& contribution : simHit.getContributions()) {
          const edm4hep::MCParticle* pMCParticle = this->findMCParticle(contribution.getParticle());
          if (nullptr == pMCParticle)
            continue;

          mcParticleToEnergyWeightMap[pMCParticle] += contribution.getEnergy();
        }
      } catch (const std::exception& exception) {
        m_algorithm.warning() << "Failed to extract calo hit to mc particle relationship: " << exception.what()
                              << endmsg;
      }
    }
  }

  for (const auto& [pCaloHit, mcParticleToEnergyWeightMap] : caloHitToEnergyWeightMap) {
    for (const auto& [pMCParticle, energyWeight] : mcParticleToEnergyWeightMap) {
      try {
        PANDORA_THROW_RESULT_IF(
            pandora::STATUS_CODE_SUCCESS, !=,
            PandoraApi::SetCaloHitToMCParticleRelationship(m_pandora, pCaloHit, pMCParticle, energyWeight))
      } catch (const pandora::StatusCodeException& statusCodeException) {
        m_algorithm.error() << "Failed to extract calo hit to mc particle relationship: "
                            << statusCodeException.ToString() << endmsg;
      }
    }
  }

  return pandora::STATUS_CODE_SUCCESS;
}

//------------------------------------------------------------------------------------------------------------------------------------------

DDMCParticleCreator::Settings::Settings()
    : m_mcParticleCollections(StringVector()), m_caloHitRelationCollections(StringVector()),
      m_trackRelationCollections(StringVector()) {}
