"""Physical constants (PDG 2024). Units: GeV."""

ALPHA = 1.0 / 137.035999084          # fine-structure constant
M_P   = 0.93827208816                # proton mass
M_E   = 0.51099895e-3                # electron mass
M_MU  = 0.1056583755                 # muon mass
M_TAU = 1.77686                      # tau mass

M_N   = 0.93956542                   # neutron mass

M_RHO  = 0.77526                     # rho(770)
M_PHI  = 1.019461                    # phi(1020)
M_JPSI = 3.096900                    # J/psi

M_PI0 = 0.1349768                    # pi0
M_PIP = 0.13957039                   # pi+
M_ETA = 0.547862                     # eta

# conversion: 1 GeV^-2 = 0.3894 mb = 0.3894e6 nb
GEV2_TO_NB = 0.3894e6
NB_TO_GEV2 = 1.0 / GEV2_TO_NB

# --------------------------------------------------------------------------- #
# radiation lengths of target materials, cm
# --------------------------------------------------------------------------- #
# Used by the pre-vertex external radiator (itarg = 1): a beam electron that
# traverses (vz - vzmin) of target before radiating loses energy with
# bt = (4/3)(vz - vzmin)/X0.  The table holds the SIMPLE, HOMOGENEOUS targets
# only -- the ones where a material name is the whole truth.
#
# It deliberately does NOT list NH3, ND3 or any other composite.  A polarised
# target is beads in liquid helium, and its effective X0 depends on the
# packing fraction, the helium fraction and the cell geometry of the run it
# came from -- numbers that belong to a campaign, not to a physical constant.
# Such a target states its own X0 in the run card (`target_X0`), where the
# value is visible and owned by whoever measured it.  A named entry here
# would look blessed and would be wrong for every run but one.
#
# NOT MODELLED, for any target: the cell windows and the upstream liquid
# helium.  Only the target material between vzmin and the vertex radiates.
X0_CM = {
    "LH2": 890.4,                    # liquid hydrogen
    "LD2": 769.1,                    # liquid deuterium
}
