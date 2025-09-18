clc   
clear
close all

% Extract Thermofluid Data For NOVEC using CoolProp

Rho = ;                   % Density
Niu =                      % Kinematic Viscosity
D = 0.0092;                      % Pipe internal diameter
A = (pi * D^2) / 4;         % Pipe cross sectional area

% Fundamental Fluid Mechanics

U = (Re * Niu)/D;
m = Rho * U * A;




Q = m * (h_in - h_out)     % Heat transfer, heater power requirement
