/* Copyright 2008-2014, Technische Universitaet Muenchen,
   Authors: Christian Hoeppner & Sebastian Neubert & Johannes Rauch

   This file is part of GENFIT.

   GENFIT is free software: you can redistribute it and/or modify
   it under the terms of the GNU Lesser General Public License as published
   by the Free Software Foundation, either version 3 of the License, or
   (at your option) any later version.

   GENFIT is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public License
   along with GENFIT.  If not, see <http://www.gnu.org/licenses/>.
*/

/** @addtogroup RKTrackRep
 * @{
 */

#ifndef genfit_MaterialEffects_h
#define genfit_MaterialEffects_h

#include "RKTools.h"
#include "AbsMaterialInterface.h"

#include <iostream>
#include <vector>

#include <TVector3.h>
#include <TGraph.h>

#include <string>
#include <sstream>
#include <fstream>
#include <iostream>
#include <memory>
#include <thread>
#include <chrono>
#include <mutex>
#include <map>

namespace genfit {

/** @brief Stepper and energy loss/noise matrix calculation
 *
 *  @author Christian H&ouml;ppner (Technische Universit&auml;t M&uuml;nchen, original author)
 *  @author Sebastian Neubert  (Technische Universit&auml;t M&uuml;nchen, original author)
 *  @author Johannes Rauch  (Technische Universit&auml;t M&uuml;nchen, author)
 *
 *  It provides functionality to limit the stepsize of an extrapolation in order not to
 *  exceed a specified maximum momentum loss. After propagation, the energy loss
 *  for the given length and (optionally) the noise matrix can be calculated.
 *  You have to set which energy-loss and noise mechanisms you want to use.
 *  At the moment, per default all energy loss and noise options are ON.
 */
class MaterialEffects {

 private:

  MaterialEffects();
  virtual ~MaterialEffects();

  static MaterialEffects* instance_;


public:

  static MaterialEffects* getInstance();
  static void destruct();

  //! set the material interface here. Material interface classes must be derived from AbsMaterialInterface.
  void init(AbsMaterialInterface* matIfc);
  bool isInitialized() { return materialInterface_ != nullptr; }

  void setNoEffects(bool opt = true) {noEffects_ = opt;}

  void setEnergyLossBetheBloch(bool opt = true) {energyLossBetheBloch_ = opt; noEffects_ = false;}
  void setNoiseBetheBloch(bool opt = true) {noiseBetheBloch_ = opt; noEffects_ = false;}
  void setNoiseCoulomb(bool opt = true) {noiseCoulomb_ = opt; noEffects_ = false;}
  void setEnergyLossBrems(bool opt = true) {energyLossBrems_ = opt; noEffects_ = false;}
  void setNoiseBrems(bool opt = true) {noiseBrems_ = opt; noEffects_ = false;}
  void ignoreBoundariesBetweenEqualMaterials(bool opt = true) {ignoreBoundariesBetweenEqualMaterials_ = opt;}
  void setMagCharge(double magCharge) {mag_charge_ = magCharge;} 

  /** @brief Select the multiple scattering model that will be used during track fit.
   *
   *  At the moment two model are available GEANE and Highland. GEANE is the model was was present in Genfit first.
   *  Note that using this function has no effect if setNoiseCoulomb(false) is set.
   */
  void setMscModel(const std::string& modelName);


  //! Calculates energy loss in the traveled path, optional calculation of noise matrix
  double effects(const std::vector<RKStep>& steps,
                 int materialsFXStart,
                 int materialsFXStop,
                 const double& mom,
                 const int& pdg,
                 M7x7* noise = nullptr);

  /**  @brief Returns maximum length so that a specified momentum loss will not be exceeded.
   *
   * The stepper returns the maximum length that the particle may travel, so that a specified relative momentum loss will not be exceeded,
   * or the next material boundary is reached. The material crossed are stored together with their stepsizes.
  */
  void stepper(const RKTrackRep* rep,
               M1x7& state7,
               const double& mom, // momentum
               double& relMomLoss, // relative momloss for the step will be added
               const int& pdg,
               Material& currentMaterial,
               StepLimits& limits,
               bool varField = true);

  void setDebugLvl(unsigned int lvl = 1);


  void drawdEdx(int pdg = 11);

  //! Sets the energy loss file by SRIM or other software
  void setEnergyLossFile(std::string file, Int_t pdg);
  //! Uses ONLY energy loss tables
  void useEnergyLossParam();

  void setGasMediumDensity(double density);

  //! Use CATIMA for multiple scattering (da2dx) instead of the Highland/PANDA parameterisation.
  //! Both genfit MSC models are fits aimed at relativistic light particles; for a slow heavy ion
  //! (a 1 MeV triton is beta*gamma ~ 0.027) they are outside their validity. CATIMA supplies the
  //! angular variance per unit thickness directly. No effect unless built with GENFIT_HAS_CATIMA.
  void setUseCatimaMSC(bool use) { useCatimaMSC_ = use; }
  bool getUseCatimaMSC() const { return useCatimaMSC_; }

  //! Use CATIMA for energy-loss straggling (domega2dx) instead of the Bohr/Urban terms.
  void setUseCatimaStraggling(bool use) { useCatimaStraggling_ = use; }
  bool getUseCatimaStraggling() const { return useCatimaStraggling_; }

  //! Use CATIMA for dE/dx itself, replacing the tabulated curve loaded by setEnergyLossFile().
  //!
  //! WHAT THIS REPLACES. Below beta*gamma = 0.05 genfit evaluates a pre-generated ASCII curve
  //! (dEdxParam) and multiplies it by ONE GLOBAL gasMediumDensity_, ignoring the material the
  //! step is actually in -- while Bethe-Bloch, used above that threshold, takes matZ_/matA_/
  //! matDensity_ from the step. The two branches therefore disagree about what material they are
  //! traversing, and the table has to be regenerated per species, per gas and per pressure.
  //! CATIMA is asked for the same quantity using the per-step material, so the density hack, the
  //! regeneration and the file plumbing all go away.
  //!
  //! fullRange = false (default) is the CONSERVATIVE choice: CATIMA replaces the table only in
  //! the branch the table served (beta*gamma < 0.05), leaving Bethe-Bloch untouched above it, so
  //! any A/B differs ONLY where the table used to be consulted. fullRange = true also replaces
  //! Bethe-Bloch, which removes the discontinuity at the handover entirely; genfit's Bethe-Bloch
  //! tracks CATIMA to 0.2-2% from 1 to 40 MeV, so this is a small change, but it is a change
  //! everywhere rather than in one branch -- validate it separately.
  //!
  //! Includes NUCLEAR stopping (dedx_n) as well as electronic, matching what the ASCII tables
  //! stored (dEdx_elec + dEdx_nucl); omitting it would under-stop the slowest steps, which is
  //! exactly the region this branch exists for.
  //!
  //! No effect unless built with GENFIT_HAS_CATIMA; falls back to the existing path per step if
  //! CATIMA cannot supply a value.
  void setUseCatimaEnergyLoss(bool use, bool fullRange = false)
  {
    useCatimaELoss_ = use;
    catimaELossFullRange_ = fullRange;
  }
  bool getUseCatimaEnergyLoss() const { return useCatimaELoss_; }
  bool getCatimaEnergyLossFullRange() const { return catimaELossFullRange_; }

private:
  //! Angular variance per unit thickness [rad^2/(g/cm2)] from CATIMA for the CURRENT
  //! material/particle/energy, or a negative value if unavailable. energy is TOTAL energy in GeV.
  double catimaDa2dx(double energy) const;
  //! Energy-loss variance per unit thickness [MeV^2/(g/cm2)] from CATIMA. <0 if unavailable.
  double catimaDomega2dx(double energy) const;
  //! Stopping power [MeV/cm] from CATIMA for the CURRENT material/particle, electronic plus
  //! nuclear, or a negative value if unavailable. energy is TOTAL energy in GeV.
  //! Note the unit: MeV/cm, matching dEdxParam(), NOT the GeV/cm that dEdxBetheBloch() returns.
  double catimaDEdx(double energy) const;

  bool useCatimaMSC_{false};
  bool useCatimaStraggling_{false};
  bool useCatimaELoss_{false};
  bool catimaELossFullRange_{false};


  //! sets charge_, mass_
  void getParticleParameters();

  bool getMomGammaBeta(double Energy,
                       double& mom, double& gammaSquare, double& gamma, double& betaSquare) const;

  //! Returns momentum loss
  /**
   * Also sets dEdx_ and E_.
   */
  double momentumLoss(double stepSign, double mom, bool linear);

  //! Calculate dEdx for a given energy
  double dEdx(double Energy);


  //! Uses Bethe Bloch formula to calculate dEdx.
  double dEdxBetheBloch(double betaSquare, double gamma, double gammasquare) const;

  //! Calculation of energy loss based on tables and parameterizations (i.e. Ziegler)
  double dEdxParam(double kinEnergy);
  
  //! calculation of energy loss straggeling
  /**  For the energy loss straggeling, different formulas are used for different regions:
    *  - Vavilov-Gaussian regime
    *  - Urban/Landau approximation
    *  - truncated Landau distribution
    *  - Urban model
    *
    *  Needs dEdx_, which is calculated in momentumLoss, so it has to be called afterwards!
    */
  void noiseBetheBloch(M7x7& noise, double mom, double betaSquare, double gamma, double gammaSquare) const;

  //! calculation of multiple scattering
  /**  This function first calcuates a MSC variance based on the current material and step length
   * 2 different formulas for the MSC variance are implemeted. One can select the formula via "setMscModel".
   * With the MSC variance and the current direction of the track a full 7D noise matrix is calculated.
   * This noise matrix is the additional noise at the end of fStep in the 7D globa cooridnate system
   * taking even the (co)variances of the position coordinates into account.
   * 
    */
  void noiseCoulomb(M7x7& noise,
                    const M1x3& direction, double momSquare, double betaSquare) const;

  //! Returns dEdx
  /** Can be called with any pdg, but only calculates dEdx for electrons and positrons (otherwise returns 0).
    * Uses a gaussian approximation (Bethe-Heitler formula with Migdal corrections).
    * For positrons, dEdx is weighed with a correction factor.
  */
  double dEdxBrems(double mom) const;

  //! calculation of energy loss straggeling
  /** Can be called with any pdg, but only calculates straggeling for electrons and positrons.
   */
  void noiseBrems(M7x7& noise, double momSquare, double betaSquare) const;



  bool noEffects_;

  bool energyLossBetheBloch_;
  bool noiseBetheBloch_;
  bool noiseCoulomb_;
  bool energyLossBrems_;
  bool noiseBrems_;

  bool ignoreBoundariesBetweenEqualMaterials_;

  const double me_; // electron mass (GeV)

  double stepSize_; // stepsize

  // cached values for energy loss and noise calculations
  double dEdx_; // Runkge Kutta dEdx
  double dEdxp_;
  double E_; // Runge Kutta Energy
  double Ep_;
  double matDensity_;
  double matZ_;
  double matA_;
  double radiationLength_;
  double mEE_; // mean excitation energy

  int pdg_;
  double charge_;
  double mag_charge_; // in units of e+
  double mass_;

  int mscModelCode_; /// depending on this number a specific msc model is chosen in the noiseCoulomb function.

  AbsMaterialInterface* materialInterface_;

  unsigned int debugLvl_;

  double maxKinEnergy_; //!< Maximimum energy of the parameterization curve
  double gasMediumDensity_;
  bool useELossParam_;
  std::ifstream eLossFile_;
  std::string   eLossFileName_;

  std::vector<std::ifstream *> eLossFiles_;
  std::map<Int_t, TGraph *> eLossCurves_;

  TGraph* eLossCurve_;
  
  // ClassDef(MaterialEffects, 1);

};

} /* End of namespace genfit */
/** @} */

#endif // genfit_MaterialEffects_h
