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

#ifndef K4GAUDIPANDORA_DDMCPARTICLECREATOR_H
#define K4GAUDIPANDORA_DDMCPARTICLECREATOR_H

#include <Api/PandoraApi.h>

#include <edm4hep/CaloHitMCParticleLinkCollection.h>
#include <edm4hep/CaloHitSimCaloHitLinkCollection.h>
#include <edm4hep/CalorimeterHit.h>
#include <edm4hep/MCParticle.h>
#include <edm4hep/MCParticleCollection.h>
#include <edm4hep/Track.h>
#include <edm4hep/TrackMCParticleLinkCollection.h>

#include <podio/ObjectID.h>

#include "Gaudi/Algorithm.h"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

typedef std::vector<const edm4hep::MCParticleCollection*> MCPCollectionVector;
typedef std::vector<const edm4hep::TrackMCParticleLinkCollection*> TrackMCLinkCollectionVector;
typedef std::vector<const edm4hep::CaloHitSimCaloHitLinkCollection*> CaloHitSimCaloHitLinkCollectionVector;
typedef std::vector<edm4hep::Track> TrackVector;
typedef std::vector<const edm4hep::CalorimeterHit*> CaloHitPtrVector;

class DDMCParticleCreator {
public:
  typedef std::vector<std::string> StringVector;

  class Settings {
  public:
    Settings();

    StringVector m_mcParticleCollections;      ///< The mc particle collections
    StringVector m_caloHitRelationCollections; ///< The SimCaloHit to CaloHit particle relations
    StringVector m_trackRelationCollections;   ///< The Track to MCParticle relation collections
    float m_bField;                            ///< Magnetic field strength
  };

  /**
   *  @brief  Constructor
   *
   *  @param  settings the creator settings
   *  @param  pandora reference to the relevant pandora instance
   *  @param  algorithm pointer to the Gaudi algorithm instance
   */
  DDMCParticleCreator(const Settings& settings, pandora::Pandora& pandora, const Gaudi::Algorithm* algorithm);

  /**
   *  @brief  Create the pandora MCParticles and their parent-daughter relationships
   *
   *  @param  mcParticles the MCParticles of the event. Pandora identifies each MCParticle by its address in this
   *          vector, so the vector must stay alive (and unmodified) until the event has been processed and Reset()
   *          has been called.
   */
  pandora::StatusCode CreateMCParticles(const std::vector<edm4hep::MCParticle>& mcParticles) const;

  /**
   *  @brief  Create Track to MCParticle relationships
   *
   *  @param  trackRelCollections the Track to MCParticle link collections
   *  @param  trackVector the tracks whose addresses were given to pandora as parent addresses
   */
  pandora::StatusCode CreateTrackToMCParticleRelationships(const TrackMCLinkCollectionVector& trackRelCollections,
                                                           const TrackVector& trackVector) const;

  /**
   *  @brief  Create CaloHit to MCParticle relationships, weighted by the energy each MCParticle deposited in the hit
   *
   *  @param  caloRelCollections the CalorimeterHit to SimCalorimeterHit link collections
   *  @param  calorimeterHits pointers to the calorimeter hits whose addresses were given to pandora as parent addresses
   */
  pandora::StatusCode
  CreateCaloHitToMCParticleRelationships(const CaloHitSimCaloHitLinkCollectionVector& caloRelCollections,
                                         const CaloHitPtrVector& calorimeterHits) const;

  /**
   *  @brief  Forget the per-event MCParticle bookkeeping
   */
  void Reset() const;

private:
  /**
   *  @brief  Find the address that was given to pandora for this MCParticle, nullptr if it is unknown
   */
  const edm4hep::MCParticle* findMCParticle(const edm4hep::MCParticle& mcParticle) const;

  /// Maps each MCParticle of the current event to the address that was given to pandora as its parent address.
  /// Handles obtained through relations (daughters, hit contributions, links) are temporaries with different
  /// addresses, so they have to be translated through this map.
  // Keyed by the podio handle (object identity). ObjectIDs cannot be used: collections created earlier in the
  // same event have no collection ID assigned yet (0xFFFFFFFF), so keys from different collections collide.
  mutable std::unordered_map<edm4hep::MCParticle, const edm4hep::MCParticle*> m_mcParticleMap;

  const Settings m_settings;           ///< The mc particle creator settings
  pandora::Pandora& m_pandora;         ///< Reference to the pandora object to create the mc particles
  const float m_bField;                ///< The magnetic field strength
  const Gaudi::Algorithm& m_algorithm; ///< Reference to the Gaudi algorithm for logging
};

#endif // #ifndef K4GAUDIPANDORA_DDMCPARTICLECREATOR_H
