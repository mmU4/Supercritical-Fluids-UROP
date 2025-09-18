function lambda = thermalConductivity_Novec649(T, rho)
% All equations from the peer-reviewed publication:
% 'Measurement and Correlation of the Thermal Conductivity of 1,1,1,2,2,4,5,5,5-Nonafluoro-4-(trifluoromethyl)-3-pentanone; R. A. Perkins, M. L. Huber, M. J. Assael, J Chem Eng Data. 2018; doi:10.1021/acs.jced.8b00132

% Constants

addpath('D:\Uni\UROP\MATLAB\Viscosity')


T_c = 441.81;      % [K]
rho_c = 606.81;    % [kg/m^3]
Pc = 1.869e6;     % [Pa]
gamma = 1.239;
nu = 0.63;
R0 = 1.02;
kB = 1.380649e-23;  % [J/K]
NA = 6.02214076e23;
M = 316.0444e-3;    % [kg/mol]
R = 8.314462618;    % [J/mol·K]

% Molar density [mol/m^3]
rho_mol = rho / M;

%% λ0(T): Dilute-gas thermal conductivity, Eq. 4

T_r = T / T_c;
Ak = [1.54022, -15.0745, 49.0451, -60.7192, 46.2647, -3.16935]*1e-3; % Table 2
aj = [-0.211741, 1.16696, -1.15574, 1.0]; % Table 2

numerator = 0; denominator = 0;
for k = 0:5
    numerator = numerator + Ak(k+1) * T_r^k;
end
for j = 0:3
    denominator = denominator + aj(j+1) * T_r^j;
end
lambda0 = numerator / denominator;

%% Δλr(ρ, T): Residual contribution

Bij = [...  % Table 2
    -0.0234542, 0.0158544;
     0.0418017, -0.0334181;
    -0.0274745, 0.0282766;
     0.00932188, -0.0103009;
    -0.00111766, 0.00147852];
rho_reduced = rho / rho_c;
T_reduced = T / T_c;

lambda_r = 0;
for i = 1:5
    lambda_r = lambda_r + (Bij(i,1) + Bij(i,2) * T_reduced) * rho_reduced^i;
end

%% Δλc(ρ, T): Critical enhancement contribution

Cp = py.CoolProp.CoolProp.PropsSI('C', 'T', T, 'D', rho, 'NOVEC649');   % J/mol·K
Cv = py.CoolProp.CoolProp.PropsSI('O', 'T', T, 'D', rho, 'NOVEC649');   % J/mol·K
eta = 1e-3 * Viscosity_NOVEC649_Final(T, rho);   % Pa·s

kappa_T = py.CoolProp.CoolProp.PropsSI('ISOTHERMAL_COMPRESSIBILITY', 'T', T, 'D', rho, 'NOVEC649'); % Isothermal compressibility

% ∂ρ/∂P|T

P = py.CoolProp.CoolProp.PropsSI('P', 'T', T, 'D', rho, 'NOVEC649');; % Pressure in pascals, only for partial derivative evaluation
P_plus = P + 2;
P_minus = P - 2;

rho_plus = py.CoolProp.CoolProp.PropsSI('D', 'T', T, 'P', P_plus, 'NOVEC649');
rho_minus = py.CoolProp.CoolProp.PropsSI('D', 'T', T, 'P', P_minus, 'NOVEC649');

drho_dP_T = (rho_plus - rho_minus) / (P_plus - P_minus);

% Critical amplitudes

Gamma = 0.061;
xi_0 = 2.51e-10;      
qd_inv = 0.334e-9;
qd = 1 / qd_inv;

% Reference temperature
TR = 1.5 * T_c;

rho_plus_R = py.CoolProp.CoolProp.PropsSI('D', 'T', TR, 'P', P_plus, 'NOVEC649');
rho_minus_R = py.CoolProp.CoolProp.PropsSI('D', 'T', TR, 'P', P_minus, 'NOVEC649');

drho_dP_TR = (rho_plus_R - rho_minus_R) / (P_plus - P_minus);

% ξ (correlation length)
xi = xi_0 * ((Pc * rho) / (Gamma * (rho_c^2)))^(nu/gamma) * (drho_dP_T - (TR/T) * drho_dP_TR)^(nu/gamma); % Equation 9

% Ω and Ω0

Cp_molar = Cp * M; Cv_molar = Cv * M;  % [J/mol·K]
arcterm = atan(qd * xi);
Omega = (2/pi) * ((Cp_molar - Cv_molar)/Cp_molar * arcterm + Cv_molar/Cp_molar * qd * xi); % Equation 7
Omega0 = (2/pi) * (1 - exp(-1/((qd * xi)^(-1) + (1/3) * (qd * xi * rho_c / rho)^2))); % Equation 8

% λ_c
lambda_c = (rho_mol * Cp_molar * R0 * kB * T) / (6 * pi * eta * xi) * (Omega - Omega0); % Equation 6

%% Overall Thermal Conductivity

lambda = lambda0 + lambda_r + lambda_c; % Equation 3

fprintf('Thermal conductivity (λ) = %.6f W/m·K\n', lambda')
%end