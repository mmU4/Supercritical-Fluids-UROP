function eta = Viscosity_NOVEC649_Final(T,rho)
% This function calculates the viscosity of NOVEC649 based on the temperature and density. it is based on:
% Measurement and Correlation of the Viscosity of 1,1,1,2,2,4,5,5,5-Nonaﬂuoro-4-(triﬂuoromethyl)-3-pentanone; C. Wen, X. Meng, M. Huber, J. Wu; Journal of Chemical and Engineering Data, Vol. 62, Issue 10; 3603-3609; 2017

%% Critical Parameters: Table 3

% https://coolprop.org/fluid_properties/fluids/Novec649.html

T_c = 441.81001489;           % [K] 
P_c = 1.869027111;            % [MPa]
Rho_c = 606.80132919;         % [kg/m3]

%% eta_0: Table 3

M_w = 316.0444;                  % [gmol^-1]
Rho_c_2 = Rho_c * 1e-3;         % Change to [g/cm3]
Rho_c_molar = Rho_c_2 / M_w;     % Convert to a molar density [mol/cm3]
Vc = 1 / Rho_c_molar;           % Reciprocal gives molar volume [cm3/mol]

omega = 0.471;                  % Acentric Factor
mu = 0.43;  % Debye
kappa = 0;  % Hydrogen bonding correction factor for associating substances

% Refer to alpha as the Lennard-Jones energy parameter (epsilon)
% divided by the Boltzmann constant

alpha = 350.84;   % Table 3 (also equals to epsilon/kb)
T_star = T/alpha;  % Page 3606 (also equals kb*T/epsilon)
mu_r = 131.3 * mu / sqrt(Vc * T_c);  % Equation 7

sigma = 0.809 * (Vc)^(1/3)*0.1; % Equation 3 [nm]

F_c = 1 - 0.2756*omega + 0.059035*(mu_r^4) + kappa; % Equation 6

omega_star = 1.16145 * (T_star)^(-0.14874) + 0.52487 * exp(-0.7732*T_star) + ...
    2.16178 * exp(-2.43787 * T_star) - 6.435e-4 * (T_star)^(0.14874) * ...
    sin(18.0323 * (T_star)^(-0.7683) - 7.2731); % Equation 4

eta_0 = F_c * (0.02669 * sqrt(M_w* T)) / (sigma^2 * omega_star); % Equation 2

%% eta_1

N_a = 6.022140857e23; % Avogadro's constant [mol-1]

sigma_m = sigma * 1e-9;      % Convert sigma from nm to m
M_w_kg_mol = M_w / 1e3;      % Convert gmol-1 to kgmol-1

% Constants for equation 12, Table 3

b0 = -19.572881;
b1 = 219.73999;
b2 = -1015.3226;
b3 = 2471.0125;
b4 = -3375.1717;
b5 = 2491.6597;
b6 = -787.26086;
b7 = 14.085455;
b8 = -0.34664158;


B_eta_star = b0 + b1*(T_star)^(-0.25) + b2*(T_star)^(-0.5) + b3*(T_star)^(-0.75) ... 
    + b4*(T_star)^(-1) + b5*(T_star)^(-1.25) + b6*(T_star)^(-1.5) + b7*(T_star)^(-2.5) ...
    + b8*(T_star)^(-5.5); % Equation 10

B_eta = B_eta_star * N_a * sigma_m^3 / M_w_kg_mol; % Equation 9

eta_1 = eta_0 * B_eta; % Equation 8

%% Delta_eta

% Coefficients for Equation 12 c1-c12 derived from Table 3

c0 = 22.0057;
c1 = 231.063;
c2 = 0.423359;
c3 = -0.122057;
c4 = 18.4610;
c5 = -11.1393;
c6 = 1.67777;


rho_r = rho / Rho_c; % Find value 
T_r = T / T_c; % Reduced temperature

delta_eta = rho_r^(2/3) * T_r^(1/2) * (c0 + (c1/(c2 + (c3 * rho_r) + ...
     (c4 * T_r) + (c5 * rho_r * T_r) + (c6 * T_r * (rho_r)^2)))); % Equation 12

%% Delta Eta C

delta_eta_c = 0; % For now zero due to lack of experimental data

%% Final Viscosity

eta = (eta_0 + rho*eta_1 + delta_eta + delta_eta_c) / 1000; % Equation 1, [mPas]

% Type: eta = Get_VIscosity_NOVEC649(a, b) in the Command Window

end