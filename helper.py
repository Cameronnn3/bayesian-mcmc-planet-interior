import numpy as np
import warnings

# --- 1. Define Physical Constants for our ADVANCED+ Mantle Model ---

# --- Phase Transition Physics (Clausius-Clapeyron) ---
P_REF_TRANSITION = 23.0e9  # Pascals (~23 GPa) at T_REF
T_REF_TRANSITION = 1800.0  # (K) Reference T for the transition
GAMMA_CLAPEYRON = 2.0e6    # (Pa / K) Clapeyron slope, e.g., ~2.0 MPa/K

# --- Compositional Dependence Coefficients ---
# How much does Si content affect baseline properties? (unitless)
C_SI_RHO = -0.5  # Si makes rock less dense
C_SI_K   = -0.3  # Si makes rock slightly less stiff

# --- Upper Mantle (UM) Properties (e.g., Ringwoodite-like) ---
RHO_0_MG_UM = 3900.0  # (kg/m^3)
K_0_MG_UM   = 200.0e9 # (Pa)
RHO_0_FE_UM = 4800.0  # (kg/m^3)
K_0_FE_UM   = 220.0e9 # (Pa)
ALPHA_UM    = 1.8e-5  # (K^-1)
CP_UM       = 1100.0  # (J kg^-1 K^-1)

# --- Lower Mantle (LM) Properties (e.g., Bridgmanite-like) ---
RHO_0_MG_LM = 4300.0  # (kg/m^3) 
K_0_MG_LM   = 260.0e9 # (Pa)
RHO_0_FE_LM = 5300.0  # (kg/m^3)
K_0_FE_LM   = 280.0e9 # (Pa)
ALPHA_LM    = 1.2e-5  # (K^-1)
CP_LM       = 1250.0  # (J kg^-1 K^-1)

# --- Shared Properties (assumed constant) ---
K_PRIME = 4.0      # K'
T_REF_EOS = 1600.0 # (K) Reference temperature for the EoS

def get_mantle_properties(P, T, composition_vector):
    """
    **A MORE COMPLICATED PYTHON IMPLEMENTATION**
    
    This function implements:
    1. (g1-like): A temperature-dependent phase transition
                   using the Clausius-Clapeyron relation.
    2. (g2-like): A multi-component mixing model where properties
                   depend on both X_Fe (Fe/Mg ratio) and Si content.
    """
    
    # --- Step 1: Calculate Composition ---
    try:
        # We now use Si, Fe_Si, and Mg_Si
        Si, Fe_Si, Mg_Si, Na2O_f, CaO_f, Al2O3_f = composition_vector
        
        if (Fe_Si + Mg_Si) == 0:
            X_Fe = 0.5 # Avoid division by zero
        else:
            X_Fe = Fe_Si / (Fe_Si + Mg_Si)
            
        # Normalize Si for sensitivity (this is a model choice)
        # e.g., assume a baseline Si of 0.15
        Si_norm = (Si - 0.15) / 0.15 
            
    except ValueError:
        X_Fe = 0.5 # Fallback
        Si_norm = 0.0 # Fallback
        
    # --- Step 2: Check for Phase Transition (Clausius-Clapeyron) ---
    # Calculate the transition pressure AT THIS TEMPERATURE
    P_transition_T = P_REF_TRANSITION + (T - T_REF_TRANSITION) * GAMMA_CLAPEYRON
    
    if P < P_transition_T:
        # --- We are in the UPPER MANTLE ---
        RHO_0_MG = RHO_0_MG_UM
        K_0_MG   = K_0_MG_UM
        RHO_0_FE = RHO_0_FE_UM
        K_0_FE   = K_0_FE_UM
        ALPHA_0  = ALPHA_UM
        C_P_0    = CP_UM
    else:
        # --- We are in the LOWER MANTLE ---
        RHO_0_MG = RHO_0_MG_LM
        K_0_MG   = K_0_MG_LM
        RHO_0_FE = RHO_0_FE_LM
        K_0_FE   = K_0_FE_LM
        ALPHA_0  = ALPHA_LM
        C_P_0    = CP_LM
        
    # --- Step 3: Mix Baseline Properties (Compositional Dependence) ---
    
    # 3a. Mix based on Fe/Mg ratio (X_Fe)
    rho_0_mix = (1.0 - X_Fe) * RHO_0_MG + X_Fe * RHO_0_FE
    K_0_mix   = (1.0 - X_Fe) * K_0_MG   + X_Fe * K_0_FE
    
    # 3b. Adjust based on Si content
    # (Higher Si_norm makes it slightly less dense and stiff)
    rho_0 = rho_0_mix * (1.0 + C_SI_RHO * Si_norm)
    K_0   = K_0_mix   * (1.0 + C_SI_K   * Si_norm)
    
    # --- Step 4: Apply Equation of State (same as before) ---
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore") 
            rho_isotherm = rho_0 * (1.0 + K_PRIME * P / K_0)**(1.0 / K_PRIME)
            if np.isnan(rho_isotherm) or rho_isotherm < 0:
                rho_isotherm = rho_0
    except (ValueError, OverflowError):
        rho_isotherm = rho_0
        
    # --- Step 5: Apply Temperature Correction (same as before) ---
    rho = rho_isotherm * (1.0 - ALPHA_0 * (T - T_REF_EOS))

    # --- Step 6: Return All Properties ---
    if np.isnan(rho) or rho < 0:
        return RHO_0_MG, ALPHA_0, C_P_0
        
    return rho, ALPHA_0, C_P_0
# --- 2b. Core Density Helper ---

# --- Physical Constants for the Core Model ---
RHO_0_CORE = 8300.0   # (kg/m^3) Zero-pressure density (e.g., for Fe-Ni-Si alloy)
K_0_CORE   = 160.0e9  # (Pa) Zero-pressure bulk modulus
K_P_CORE   = 4.5      # K' (first derivative of K_0)

# --- Thermal Properties for the Core ---
# (These are approximations for iron at core-like conditions)
ALPHA_CORE = 1.0e-5   # (K^-1) Volumetric thermal expansion coefficient
T_REF_CORE = 5000.0   # (K) The reference temperature for the EoS parameters above

def get_core_density(P, T):
    """
    A more advanced core EoS that includes thermal expansion.
    
    This function:
    1. Calculates the density at a reference temperature (T_REF_CORE)
       using a Tait-Murnaghan Equation of State (compression from P).
    2. Applies a linear thermal expansion correction based on the
       actual temperature (T).
    """
    
    # --- Step 1: Calculate Isothermal Density from Pressure ---
    # This is the density the core *would* have at T_REF_CORE
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore") # Suppress nan/zero-divide warnings
            
            rho_isotherm = RHO_0_CORE * (1.0 + K_P_CORE * P / K_0_CORE)**(1.0 / K_P_CORE)
            
            if np.isnan(rho_isotherm) or rho_isotherm < 0:
                rho_isotherm = RHO_0_CORE # Fallback
                
    except (ValueError, OverflowError):
        rho_isotherm = RHO_0_CORE # Fallback

    # --- Step 2: Apply Thermal Correction ---
    # rho(T) = rho_ref * (1 - alpha * (T - T_ref))
    # This makes the core less dense if T is hotter than T_REF_CORE
    # and denser if T is cooler.
    
    rho_final = rho_isotherm * (1.0 - ALPHA_CORE * (T - T_REF_CORE))

    if np.isnan(rho_final) or rho_final < 0:
        return RHO_0_CORE # Final safety check
        
    return rho_final

