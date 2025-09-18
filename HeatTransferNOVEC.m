% This script performs a semi-comprehensive heat transfer analysis on the electrical pre-heater

clc
clear
close all

addpath('D:\Uni\UROP\MATLAB\Viscosity')

% Constants

T_air = 298;                     % Air temperature [K]
T_wire = 800;                    % Wire temperature [K]
T_pipe = 400;                    % Pipe temperature [K]
T_novec = 500;                   % Novec temperature [K]

P = 25e5;                        % Pressure [Pa]
U = 0.2;                         % Bulk flow speed [m/s]

lambda_pipe = 20;                % Find the exact material of the pipe
lambda_novec = 0.1;              % Find something

D = 0.0159;                      % Internal diameter of pipe
A = (pi * D^2) / 4;              % Internal cross sectional area of pipe

rho = py.CoolProp.CoolProp.PropsSI('D', 'T', T_novec, 'P', P, 'NOVEC649'); % Density of NOVEC at given T and P
mu = Viscosity_NOVEC649_Final(T_novec, rho) / 1000; % Viscosity [Pas]

T = T_novec - 273.15;

Cp = 1091.9 + 0.3419 * T + 0.0039 * T^2; % 3M NOVEC649 Engineered Fluid Datasheet

niu = mu / rho; % Definition of kinematic visocsity
alpha = lambda_novec / (rho * Cp); % Definition of thermal diffusivity 

% Correlations

Re = rho * U * D / mu;                  % Reynolds number definition
Pr = niu / alpha;                       % Prandlt number definition

Nu = 0.332 * (Re ^ 1/2) * (Pr ^ 1/3);   % Nusselt number correlation, only for laminar flow?
h_novec = Nu * lambda_novec / D;        % Heat transfer coefficient of NOVEC

% Conduction

length = 0.05;  % Need to find
Q_cond = A * lambda_pipe * (T_wire - T_pipe) / length;

% Convection

h_air = 10; % Heat transfer coefficient of ambient air
Q_conv_air = h_air * A * (T_wire - T_air); % Newton's law of cooling
Q_conv_novec = h_novec * A * (T_novec - T_pipe); % Newton's law of cooling

% Radiation

epsilon = 0.8;                   % Emissivity of fibreglass
sigma = 5.670367e-8;             % Stefan-Boltzmann constant [W/m^2K^4]

Q_rad_wire = epsilon * sigma * A * (T_wire^4);  % Radiative heat transfer

% Overall Heat Transfer

Q_into_novec = Q_conv_novec + Q_cond;
Q_total = Q_conv_air + Q_conv_novec + Q_cond + Q_rad_wire;

fprintf('Heat Transfer = %.3f W\n\n', Q_total);

Gamma = (Q_into_novec / Q_total) * 100; % Heater efficiency

fprintf('Efficiency = %.3f%% \n', Gamma)