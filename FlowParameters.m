% The purpose of this script is to find the actual heat transfer required for the heater based on fluid dynamic transport properties

clc
clear
close all

addpath('D:\Uni\UROP\MATLAB\Viscosity')

% Thermodynamic Parameters

T_pre_heater = 298; % Temperature (Kelvin) - taken as 25 degC for now
T_test_section = 523.15; % Temperature (Kelvin) - taken as 250 degC for now
P = 25e5; % Pressure (Pa) - Operating pressure (depends on experiment progress)

% CoolProp

rho = py.CoolProp.CoolProp.PropsSI('D', 'T', T_test_section, 'P', P, 'NOVEC649'); % Density of NOVEC at given T and P
eta = Viscosity_NOVEC649_Final(T_test_section, rho) / 1000; % Viscosity [Pas]
h1 = py.CoolProp.CoolProp.PropsSI('H', 'T', T_pre_heater, 'P', P, 'NOVEC649');  % Enthalpy [J/kg]
h2 = py.CoolProp.CoolProp.PropsSI('H', 'T', T_test_section, 'P', P, 'NOVEC649');  % Enthalpy [J/kg]

% lambda = py.CoolProp.CoolProp.PropsSI('L', 'T', T_test_section, 'P', P, 'NOVEC649'); % Thermal Conductivity [W/mK]

% Flow parameters

Re = 5000; % Turbulent flow regime [dimensionless]
D = 0.01590; % Measure internal diamter ! Pipe diameter inside test section and heater [m] (3/4 inch)
A = pi * D^2 / 4; % Pipe cross sectional area [m2] (3/4 inch)

% Final calculations

niu = eta / rho; % Kinematic viscosity [m2/s]

U = Re * niu / D; % Bulk flow velocity [m/s]
mfr = rho * U * A; % Mass flow rate [kg/s]

Q = mfr * (h2 - h1); % Theoretical eat transfer required into heater

% Heat transfer incorporating heat losses into surroundings via natural phenomena

gamma = 0.65; % Heat transfer efficiency
Q_actual = Q / gamma;

fprintf('Q_actual = %.6f W\n', Q_actual) % Actual Heat Transfer Required by Heater Wire (Watts)