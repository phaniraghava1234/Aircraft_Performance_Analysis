import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import math # For mathematical functions like log, pi, etc.

# --- Import functions and constants from our custom module ---
# Reference: Standard Python module import practice.
# This allows using functions like isa_model and constants like RHO_SL_KGM3 defined in aircraft_functions.py
from aircraft_functions import isa_model, RHO_SL_KGM3, G0, R_AIR, GAMMA
from aircraft_functions import calculate_dynamic_pressure, calculate_lift, calculate_drag, thrust_required, calculate_v_stall 

#Define Comprehensive Aircraft Parameters ---
# Reference:
# - Values are illustrative, inspired by a light general aviation aircraft (e.g., Cessna 172) for the 'prop' type.
# - Parameters chosen based on typical inputs for aircraft performance analysis as described in:
#   - Anderson, John D. Jr. "Aircraft Performance and Design." McGraw-Hill, 1999.
#   - Raymer, Daniel P. "Aircraft Design: A Conceptual Approach." AIAA Education Series.
# All parameters are defined in SI units (meters, kilograms, seconds, Newtons, Watts, Pascals, Kelvin)
aircraft_params = {
    # 1. Weights & Capacities (Newtons, kg)
    # Note: Masses are converted to Newtons (mass * g0) for consistency in force calculations.
    'weight_ref_N': 1100 * G0, # Reference weight for calculations (e.g., typical operating weight in Newtons)
                               # Using a value slightly less than MTOW for typical cruise/climb analysis.
    'weight_MTOW_N': 1111 * G0, # Maximum Takeoff Weight (N) - Cessna 172 example: 2450 lbs = 1111 kg
    'weight_MLW_N': 1111 * G0,  # Maximum Landing Weight (N) - For C172, MLW = MTOW
    'weight_OEW_N': 767 * G0,   # Operating Empty Weight (N) - Cessna 172 example: 1697 lbs = 767 kg
    'fuel_capacity_kg': 159,    # Maximum usable fuel load capacity (kg) - Cessna 172 example: 53 gal = 159 kg (at 0.72 kg/L)
    'payload_capacity_kg': 344, # Max Payload (MTOW - OEW - Max Fuel) for range diagram purposes.

    # 2. Dimensions & Geometry (m, m^2, dimensionless)
    'wing_area_m2': 16.2,         # Wing reference area (m^2) - Cessna 172 example: 174 sq ft = 16.2 m^2
    'wing_span_m': 11.0,          # Wing span (m) - Cessna 172 example: 36 ft 1 in = 11.0 m
    'aspect_ratio': (11.0**2) / 16.2, # Aspect Ratio (dimensionless) - calculated from b and S

    # 3. Aerodynamic Coefficients (Dimensionless, for different configurations)
    # Oswald efficiency factor (e) - affects induced drag (K = 1 / (pi * AR * e))
    'oswald_efficiency_clean': 0.75, # Typical value for general aviation aircraft
    'oswald_efficiency_TO': 0.70,    # Slightly lower efficiency with takeoff flaps
    'oswald_efficiency_Land': 0.65,  # Even lower efficiency with full landing flaps

    # Zero-Lift Drag Coefficient (CD0)
    'cd0_clean': 0.025,           # Typical value for clean configuration (no gear/flaps)
    'cd0_TO': 0.040,              # Higher with landing gear and takeoff flaps deployed
    'cd0_Land': 0.080,            # Highest with landing gear and full landing flaps

    # Induced Drag Factor (K) - calculated based on aspect_ratio and oswald_efficiency
    # These will be used to define the true drag polar for simulating data, and for performance calcs
    'k_clean': 1 / (np.pi * ((11.0**2) / 16.2) * 0.75),
    'k_TO': 1 / (np.pi * ((11.0**2) / 16.2) * 0.70),
    'k_Land': 1 / (np.pi * ((11.0**2) / 16.2) * 0.65),

    # Maximum Lift Coefficient (CL_max) for positive stall
    'cl_max_clean': 1.4,          # Max CL clean (no flaps)
    'cl_max_TO': 1.8,             # Max CL with takeoff flaps
    'cl_max_Land': 2.2,           # Max CL with full landing flaps

    # Minimum (most negative) Lift Coefficient for negative stall (optional, for V-n)
    'cl_min_clean': -0.8,         # Typical value for inverted flight/negative G stall

    # Drag coefficient increments (added to CD0_clean for specific states, or already part of TO/Land CD0s)
    # If CD0_TO and CD0_Land already include these, these increments are redundant for total CD0.
    # They are useful for understanding individual contributions, or if calculating CD dynamically.
    'cd_gear_increment': 0.015,   # Typical increment for landing gear extended
    'cd_flaps_TO_increment': 0.010, # Typical increment for takeoff flap setting
    'cd_flaps_Land_increment': 0.040, # Typical increment for landing flap setting (beyond TO)
    'cd_speedbrake_increment': 0.050, # Typical increment for speed brakes deployed

    # 4. Structural Limits (dimensionless load factor 'g')
    'n_max_limit': 3.8,           # Max positive load factor (e.g., for normal category aircraft)
    'n_min_limit': -1.5,          # Min negative load factor

    # 5. Speed Limits (Design Speeds - True Airspeed in m/s)
    # Conversions: 1 knot = 0.514444 m/s, 1 mph = 0.44704 m/s
    'v_mo_ms': 150 * 0.514444,    # Maximum Operating Speed (Vmo) in m/s (approx. 150 knots for C172)
    'v_c_ms': 120 * 0.514444,     # Design Cruise Speed (Vc) in m/s (approx. 120 knots for C172)
    'v_d_ms': 180 * 0.514444,     # Design Dive Speed (Vd) in m/s (approx. 180 knots for C172)
    'v_max_limit_ms': 180 * 0.514444, # The highest speed shown on the V-n diagram (using Vd)

    # Reference speed factors (dimensionless) - applied to stall speed (Vs) at relevant configurations
    # These factors are often derived from regulations (e.g., FAR Part 23)
    'v_r_factor': 1.1,            # Rotation speed factor (Vr = 1.1 * Vs_TO)
    'v_lof_factor': 1.2,          # Liftoff speed factor (Vlof = 1.2 * Vs_TO, minimum)
    'v_td_factor': 1.15,          # Touchdown speed factor (Vtd = 1.15 * Vs_Land)

    # 6. Engine/Propulsion Model Parameters
    'engine_type': 'prop',        # String: 'jet' or 'prop' - defines which engine model to use

    # --- Propeller Engine Example Parameters (Cessna 172-like) ---
    'max_power_sl_W': 119310, # Max Power at Sea Level, ISA (Watts) - approx 160 hp (converted)
                              # Reference: Cessna 172 engines are typically 160-180 hp
    'power_lapse_exponent': 0.7,   # Exponent for altitude effect on power (Power ~ (rho/rho_sl)^exp)
                                   # Typical range 0.6-0.8 for normally aspirated piston engines
    'power_speed_factor': 0.0005,  # Parameter for linear speed effect on power (P = P_max * (1 - k*V))
                                   # Simplified: Represents slight power decrease at higher speeds for fixed-pitch props
    'sfc_sl_per_sec': 8.35e-8, # Specific Fuel Consumption at SL, ISA (kg / (W*s))
                               # Reference: 0.5 lbs/hp/hr for piston, converted to SI: (0.5 * 0.453592) / (745.7 * 3600) = 8.35e-8 kg/W/s

    # --- Jet Engine Example Parameters (Uncomment and set 'engine_type' to 'jet' to use) ---
    # 'max_thrust_sl_N': 20000,      # Max Static Thrust at Sea Level, ISA (Newtons) - e.g., for a small business jet (20 kN)
    # 'thrust_lapse_exponent': 0.8,  # Exponent for altitude effect on thrust (Thrust ~ (rho/rho_sl)^exp)
    # 'thrust_speed_factor': 0.001,  # Parameter for linear speed effect on thrust (T = T_max * (1 - k*V))
    # 'tsfc_sl_per_sec': 1.4e-5, # Thrust Specific Fuel Consumption at SL, ISA (kg / (N*s))
    #                            # Reference: 0.5 lbs/(lbf*hr) for jet, converted to SI: (0.5 * 0.453592) / (4.44822 * 3600) = 1.4e-5 kg/(N*s)
    # Note: For simplicity, fuel consumption lapse with altitude/speed is often ignored or very simplified in these models.

    # 7. Ground Operations Parameters (dimensionless)
    # Reference: Typical values for runway conditions.
    'mu_rolling': 0.02,           # Coefficient of rolling friction (e.g., asphalt runway)
    'mu_braking': 0.40,           # Coefficient of braking friction (e.g., dry asphalt, full braking)
    'cl_ground_roll_TO': 0.3,     # Representative Lift Coefficient during takeoff ground roll (for friction calculation)
    'cl_ground_roll_Land': 0.8,   # Representative Lift Coefficient during landing ground roll (for friction calculation)

    # 8. Atmospheric Parameters (ISA Standard - Fixed, used for consistency if not imported from constants directly)
    # These are already defined globally in aircraft_functions.py, but included here for completeness of parameter list
    # 'isa_sl_rho_kgm3': 1.225,
    # 'isa_sl_temp_K': 288.15,
    # 'isa_lapse_rate_K_per_m': -0.0065,
    # 'isa_tropopause_alt_m': 11000,
    # 'isa_tropopause_temp_K': 216.65,
}

# --- Task 1.6: Simulate Flight Test Data for Clean Config Drag Polar ---
# Reference:
# - Concept of drag polar estimation from flight test data: Anderson, Chapter 4, "Performance of Piston-Powered Airplanes."
# - Simulation involves generating data based on a known (true) drag polar and adding noise.
# This section defines the 'true' drag polar that we are trying to recover from simulated 'measurements'.

print("--- Simulating Flight Test Data for Drag Polar ---")

# Define the 'true' aerodynamic coefficients for the clean configuration
# These are the values the simulated aircraft *actually* has, which we'll try to 'discover'
true_cd0_clean = aircraft_params['cd0_clean']
true_k_clean = aircraft_params['k_clean']
true_cl_max_clean = aircraft_params['cl_max_clean']
# Assuming the reference weight for simulation
simulation_weight_N = aircraft_params['weight_ref_N']
wing_area = aircraft_params['wing_area_m2']

# Simulation conditions: Sea Level, over a range of realistic speeds for level flight
sim_altitude_m = 0
isa_data_sim = isa_model(sim_altitude_m)
rho_sim = isa_data_sim['rho_kgm3']

# Generate a range of True Airspeeds (TAS) for simulation
# From slightly above stall speed to a reasonable cruise speed for level flight
# First, calculate stall speed at sim_altitude_m, for the given weight
q_at_stall = (simulation_weight_N / wing_area) / true_cl_max_clean
vs_sim_ms = np.sqrt(2 * q_at_stall / rho_sim)

# Define simulation velocities: from 1.1 * Vs to Vc_ms, with some margin
# np.linspace creates evenly spaced numbers over a specified interval.
sim_velocities_ms = np.linspace(vs_sim_ms * 1.1, aircraft_params['v_c_ms'] * 1.1, 50) # 50 data points

# Initialize lists to store simulated Lift Coefficient (CL) and Drag Coefficient (CD)
sim_cl_data = []
sim_cd_data = []

# Simulate data points
for vel_ms in sim_velocities_ms:
    q_sim = calculate_dynamic_pressure(rho_sim, vel_ms)

    # In level flight, Lift = Weight
    cl_current = simulation_weight_N / (q_sim * wing_area)

    # Only include data points that are below CL_max (i.e., not stalled)
    if cl_current <= true_cl_max_clean:
        # Calculate 'true' drag coefficient for this CL
        cd_true = true_cd0_clean + true_k_clean * cl_current**2

        # Add some random noise to simulate 'measurement error' in flight test
        # np.random.normal(mean, standard_deviation, size)
        cd_measured = cd_true + np.random.normal(0, scale=0.003) # Scale of 0.003 is typical noise level

        sim_cl_data.append(cl_current)
        sim_cd_data.append(cd_measured)

# Convert lists to NumPy arrays for easier manipulation
sim_cl_data = np.array(sim_cl_data)
sim_cd_data = np.array(sim_cd_data)

print(f"Simulated {len(sim_cl_data)} data points for Drag Polar.")
# print(f"Sample CLs: {sim_cl_data[:5]}") # Uncomment for debugging
# print(f"Sample CDs: {sim_cd_data[:5]}") # Uncomment for debugging
print("--------------------------------------------------\n")


# --- Task 1.7: Estimate & Plot Drag Polar ---
# Reference:
# - Curve fitting with scipy.optimize.curve_fit: https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.curve_fit.html
# - Mathematical form of parabolic drag polar: CD = CD0 + K * CL^2 (Anderson, Chapter 1).

print("--- Estimating Drag Polar ---")

# Define the model function for curve fitting: CD = CD0 + K * CL^2
def drag_polar_model(cl_data, cd0, K):
    """
    Parabolic drag polar model function for curve fitting.
    CD = CD0 + K * CL^2
    """
    return cd0 + K * cl_data**2

# Perform the curve fitting
# We're fitting sim_cd_data (y-values) against sim_cl_data (x-values) using drag_polar_model.
# popt contains the optimal parameters (cd0, K). pcov is the covariance matrix.
try:
    popt, pcov = curve_fit(drag_polar_model, sim_cl_data, sim_cd_data,
                           p0=[aircraft_params['cd0_clean'], aircraft_params['k_clean']]) # Initial guess
    cd0_est, k_est = popt
    print(f"Estimated CD0 (clean config): {cd0_est:.5f}")
    print(f"Estimated K (clean config): {k_est:.5f}")
    print(f"True CD0 (from params): {true_cd0_clean:.5f}")
    print(f"True K (from params): {true_k_clean:.5f}")
except RuntimeError as e:
    print(f"Error during curve fitting: {e}. Check simulated data or initial guess.")
    cd0_est, k_est = np.nan, np.nan # Set to NaN if fitting fails

print("---------------------------\n")

# --- Plotting the Estimated Drag Polar ---
# Reference: Matplotlib documentation for scatter plots and line plots.
# https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.scatter.html
# https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.plot.html

plt.figure(figsize=(10, 6))

# Plot the simulated data points
plt.scatter(sim_cl_data, sim_cd_data, label='Simulated Data (with noise)', s=10, color='blue', alpha=0.6)

# Plot the fitted drag polar curve
# Generate a smooth range of CL values for the fitted curve
cl_plot_range = np.linspace(np.min(sim_cl_data), np.max(sim_cl_data) * 1.1, 100)
cd_fitted_curve = drag_polar_model(cl_plot_range, cd0_est, k_est)
plt.plot(cl_plot_range, cd_fitted_curve, label=f'Fitted Drag Polar: $C_D = {cd0_est:.5f} + {k_est:.5f} C_L^2$', color='red', linestyle='--')

# Plot the 'true' drag polar (without noise) for comparison
cd_true_curve = drag_polar_model(cl_plot_range, true_cd0_clean, true_k_clean)
plt.plot(cl_plot_range, cd_true_curve, label=f'True Drag Polar: $C_D = {true_cd0_clean:.5f} + {true_k_clean:.5f} C_L^2$', color='green', linestyle=':')


plt.xlabel('$C_L$ (Lift Coefficient)')
plt.ylabel('$C_D$ (Drag Coefficient)')
plt.title('Estimated Drag Polar from Simulated Flight Test Data (Clean Configuration)')
plt.grid(True)
plt.legend()
plt.xlim(left=0) # Ensure CL starts from 0 or slightly negative
plt.ylim(bottom=0) # Ensure CD starts from 0 or slightly negative
plt.show(block=False) # Use block=False to allow script to continue while plot is open
                       # (plt.show() with block=True will halt execution)
                       # Or use plt.savefig('drag_polar.png') instead if running in automated environment
plt.savefig('drag_polar.png')


# ---  Implement Simplified Engine Model Function (thrust_available) ---
# Reference: Anderson, John D. Jr. "Aircraft Performance and Design." Chapter 3, "Propulsion."
# Simplified models: Power/Thrust lapse with altitude using density ratio to an exponent.
# Linear reduction with speed for simplicity.
def thrust_available(altitude_m, velocity_ms, params):
    """
    Calculates the available thrust from the engine based on altitude and velocity.
    Simplification: Uses simple lapse models for altitude and speed.
    Args:
        altitude_m (float): Altitude in meters.
        velocity_ms (float): True airspeed in m/s.
        params (dict): Aircraft parameters dictionary.
    Returns:
        float: Thrust Available in Newtons.
    """
    isa_data = isa_model(altitude_m)
    rho = isa_data['rho_kgm3']
    rho_sl = RHO_SL_KGM3 # Use the imported global constant for SL density

    if params['engine_type'] == 'prop':
        # Propeller engine model (Power Available)
        PA_sl = params['max_power_sl_W']
        lapse_factor = (rho / rho_sl)**params['power_lapse_exponent']
        speed_factor = (1 - params['power_speed_factor'] * velocity_ms)
        PA = PA_sl * lapse_factor * max(0.0, speed_factor) # Ensure power is not negative

        # Convert power to thrust. Handle very low speeds to avoid division by zero.
        # For ground roll/static thrust, a minimum non-zero velocity is often used.
        min_vel_for_thrust = 1.0 # m/s
        thrust = PA / max(velocity_ms, min_vel_for_thrust)
        return thrust
    elif params['engine_type'] == 'jet':
        # Jet engine model (Thrust Available)
        TA_sl = params['max_thrust_sl_N']
        lapse_factor = (rho / rho_sl)**params['thrust_lapse_exponent']
        speed_factor = (1 - params['thrust_speed_factor'] * velocity_ms)
        thrust = TA_sl * lapse_factor * max(0.0, speed_factor) # Ensure thrust is not negative
        return thrust
    else:
        raise ValueError("Unknown engine_type. Must be 'jet' or 'prop'.")


# --- Implement Simplified Fuel Burn Rate Model Function (fuel_burn_rate) ---
# Reference: Anderson, John D. Jr. "Aircraft Performance and Design." Chapter 3, "Propulsion."
# Simplified models: Assumes constant TSFC/SFC with respect to altitude/speed for simplicity.
def fuel_burn_rate(current_thrust_N, current_velocity_ms, params):
    """
    Calculates the fuel burn rate in kg/s.
    Simplification: Assumes constant TSFC/SFC (no lapse with altitude/speed for simplicity).
    Args:
        current_thrust_N (float): Current thrust in Newtons.
        current_velocity_ms (float): Current true airspeed in m/s.
        params (dict): Aircraft parameters dictionary.
    Returns:
        float: Fuel burn rate in kg/s.
    """
    if params['engine_type'] == 'jet':
        # For jet engines, fuel burn is typically proportional to thrust
        # F_dot = TSFC * Thrust
        if 'tsfc_sl_per_sec' not in params:
             raise ValueError("TSFC parameter missing for jet engine fuel burn calculation.")
        fuel_dot_kg_s = params['tsfc_sl_per_sec'] * current_thrust_N
        return fuel_dot_kg_s
    elif params['engine_type'] == 'prop':
        # For propeller engines, fuel burn is typically proportional to power
        # F_dot = SFC * Power, where Power = Thrust * Velocity
        if 'sfc_sl_per_sec' not in params:
             raise ValueError("SFC parameter missing for prop engine fuel burn calculation.")
        # Handle very low speeds for power calculation to avoid issues
        current_power_W = current_thrust_N * max(current_velocity_ms, 0.1) # Minimum velocity for power calc
        fuel_dot_kg_s = params['sfc_sl_per_sec'] * current_power_W
        return fuel_dot_kg_s
    else:
        raise ValueError("Unknown engine_type for fuel_burn_rate. Must be 'jet' or 'prop'.")

# --- Main execution block (will be populated in later steps) ---
if __name__ == "__main__":
    print("Aircraft Performance Analysis Main Script Initialized\n")

    # Example of how to use isa_model and aircraft_params now:
    isa_data_sl = isa_model(0)
    print(f"Sea Level Density from main script: {isa_data_sl['rho_kgm3']:.4f} kg/m^3")
    print(f"Aircraft Reference Weight: {aircraft_params['weight_ref_N']:.2f} N")

    # Example of using thrust_available and fuel_burn_rate
    test_altitude = 0 # meters
    test_velocity = 50 # m/s (approx 100 knots)
    print(f"\n--- Testing Engine & Fuel Burn Models at {test_altitude}m, {test_velocity}m/s ---")

    try:
        thrust_output = thrust_available(test_altitude, test_velocity, aircraft_params)
        print(f"Thrust Available: {thrust_output:.2f} N")

        fuel_burn_output = fuel_burn_rate(thrust_output, test_velocity, aircraft_params)
        print(f"Fuel Burn Rate: {fuel_burn_output:.6f} kg/s ({fuel_burn_output * 3600:.2f} kg/hr)")
    except ValueError as e:
        print(f"Error during engine/fuel burn test: {e}. Please check aircraft_params and engine_type.")



    # --- Testing Thrust Required Model at 0m, 50m/s ---
    print(f"\n--- Testing Thrust Required Model at {test_altitude}m, {test_velocity}m/s ---")
    try:
        # For level flight (climb_angle_rad = 0)
        tr_level = thrust_required(test_altitude, test_velocity, aircraft_params['weight_ref_N'],
                                   aircraft_params['wing_area_m2'], cd0_est, k_est, climb_angle_rad=0)
        print(f"Thrust Required (Level Flight): {tr_level:.2f} N")

        # For a small climb angle (e.g., 5 degrees)
        climb_angle_deg = 5
        climb_angle_rad = np.deg2rad(climb_angle_deg)
        tr_climb = thrust_required(test_altitude, test_velocity, aircraft_params['weight_ref_N'],
                                   aircraft_params['wing_area_m2'], cd0_est, k_est, climb_angle_rad)
        print(f"Thrust Required ({climb_angle_deg} deg climb): {tr_climb:.2f} N")

    except Exception as e:
        print(f"Error during thrust required test: {e}.")

# ... (after Thrust Required test) ...

    # --- Testing Stall Speed Function (calculate_v_stall) ---
    print("\n--- Testing Stall Speed Function ---")
    vn_altitude_m = 0 # Sea Level for V-n diagram
    isa_data_vn = isa_model(vn_altitude_m)
    rho_vn = isa_data_vn['rho_kgm3']
    
    test_n_positive = 1.0 # Level flight
    test_n_max = aircraft_params['n_max_limit']
    test_n_min = aircraft_params['n_min_limit']

    try:
        vs_level_ms = calculate_v_stall(test_n_positive, rho_vn, aircraft_params['weight_ref_N'],
                                        aircraft_params['wing_area_m2'], aircraft_params['cl_max_clean'])
        print(f"Stall speed at {vn_altitude_m}m, n=1 (level flight): {vs_level_ms:.2f} m/s ({vs_level_ms * 1.94384:.2f} knots)")

        vs_nmax_ms = calculate_v_stall(test_n_max, rho_vn, aircraft_params['weight_ref_N'],
                                       aircraft_params['wing_area_m2'], aircraft_params['cl_max_clean'])
        print(f"Stall speed at {vn_altitude_m}m, n={test_n_max:.1f} (pos limit): {vs_nmax_ms:.2f} m/s ({vs_nmax_ms * 1.94384:.2f} knots)")

        vs_nmin_ms = calculate_v_stall(test_n_min, rho_vn, aircraft_params['weight_ref_N'],
                                       aircraft_params['wing_area_m2'], aircraft_params['cl_min_clean'])
        print(f"Stall speed at {vn_altitude_m}m, n={test_n_min:.1f} (neg limit): {vs_nmin_ms:.2f} m/s ({vs_nmin_ms * 1.94384:.2f} knots)")

        # Test invalid case (n=0 for positive CL_max)
        vs_zero_n = calculate_v_stall(0, rho_vn, aircraft_params['weight_ref_N'],
                                      aircraft_params['wing_area_m2'], aircraft_params['cl_max_clean'])
        print(f"Stall speed at n=0 (expected NaN): {vs_zero_n}")

    except Exception as e:
        print(f"Error during stall speed test: {e}.")

    print("\n--- End of  Setup ---\n")

    # ==========================================
    #  Plot V-n Diagram
    # ==========================================
    print("\n--- Plotting V-n Diagram ---")
    
    # 1. Setup V-n Parameters
    vn_altitude = 0  # Sea Level
    rho_vn = isa_model(vn_altitude)['rho_kgm3']
    w_ref = aircraft_params['weight_ref_N']
    s_ref = aircraft_params['wing_area_m2']
    cl_max = aircraft_params['cl_max_clean']
    cl_min = aircraft_params['cl_min_clean'] # Negative stall limit
    n_max = aircraft_params['n_max_limit']
    n_min = aircraft_params['n_min_limit']
    v_max_plot = aircraft_params['v_max_limit_ms'] * 1.1 # Plot slightly past V_limit
    
    # 2. Generate Data for Stall Lines (The Curved Boundaries)
    # Create an array of Load Factors 'n' from 0 up to n_max
    n_positive_range = np.linspace(0.1, n_max, 50) 
    # Calculate corresponding Stall Speeds for these load factors
    v_stall_positive = calculate_v_stall(n_positive_range, rho_vn, w_ref, s_ref, cl_max)
    
    # Do the same for negative load factors
    n_negative_range = np.linspace(n_min, -0.1, 50)
    v_stall_negative = calculate_v_stall(n_negative_range, rho_vn, w_ref, s_ref, cl_min)

    # 3. Calculate Maneuvering Speed (Va)
    # Va is the stall speed at the maximum load factor (n_max)
    va_ms = calculate_v_stall(n_max, rho_vn, w_ref, s_ref, cl_max)
    print(f"Calculated Maneuvering Speed (Va): {va_ms:.2f} m/s ({va_ms * 1.94384:.2f} knots)")

    # 4. Plotting
    plt.figure(figsize=(10, 7))
    
    # A. Plot Aerodynamic Stall Limits (The Curves)
    plt.plot(v_stall_positive, n_positive_range, 'b-', linewidth=2, label='Positive Stall Limit (+CL_max)')
    plt.plot(v_stall_negative, n_negative_range, 'r-', linewidth=2, label='Negative Stall Limit (CL_min)')
    
    # B. Plot Structural Limits (The Horizontal Lines)
    # Line from Va to V_max at n_max
    plt.hlines(n_max, va_ms, aircraft_params['v_max_limit_ms'], colors='k', linestyles='-', linewidth=2, label='Structural Limit (+n_max)')
    # Line for negative limit
    # Calculate negative maneuver speed (stall at n_min) for the start of the line
    v_stall_n_min = calculate_v_stall(n_min, rho_vn, w_ref, s_ref, cl_min)
    plt.hlines(n_min, v_stall_n_min, aircraft_params['v_max_limit_ms'], colors='k', linestyles='-', linewidth=2)
    
    # C. Plot Speed Limit (The Vertical Line)
    plt.vlines(aircraft_params['v_max_limit_ms'], n_min, n_max, colors='r', linestyles='--', linewidth=3, label='V_max Limit (Vd/Vmo)')
    
    # D. Connect the "Corner" points to close the envelope visually
    # Connect positive stall curve end to structural limit start
    plt.plot([v_stall_positive[-1], va_ms], [n_positive_range[-1], n_max], 'b-', linewidth=2)
    # Connect negative stall curve end to structural limit start
    plt.plot([v_stall_negative[0], v_stall_n_min], [n_negative_range[0], n_min], 'r-', linewidth=2)

    # 5. Formatting
    plt.title(f'V-n Flight Envelope (Sea Level, Weight={w_ref/9.81:.0f}kg)')
    plt.xlabel('True Airspeed (m/s)')
    plt.ylabel('Load Factor (n)')
    plt.grid(True, which='both')
    plt.axhline(0, color='black', linewidth=0.5)
    plt.axvline(0, color='black', linewidth=0.5)
    
    # Annotations for Key Points
    plt.text(va_ms, n_max + 0.1, f'$V_a$ (Corner Speed)\n{va_ms:.1f} m/s', ha='center')
    plt.text(aircraft_params['v_max_limit_ms'], 0, f'$V_{{max}}$\n{aircraft_params["v_max_limit_ms"]:.1f} m/s', ha='right', va='bottom')
    
    # Shade the Flight Envelope
    # We can use fill_between logic or just keep it simple with lines for now. 
    # A simple way to highlight the valid region is filling between 0 and n_max bounded by Va
    
    plt.legend(loc='best')
    plt.xlim(0, v_max_plot)
    plt.ylim(n_min - 1, n_max + 1)
    
    # Save the figure (optional) or show
    plt.savefig('Vn_Diagram.png')
    plt.show(block=False)