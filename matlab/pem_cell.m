function out = pem_cell(i, p)
%PEM_CELL Steady-state voltage of a PEM water electrolysis cell.
%   out = PEM_CELL(i) uses default parameters; i is in A/cm^2.
%   out = PEM_CELL(i, Name=Value) overrides them. Names:
%   temperature (K), p_h2 (bar), p_o2 (bar), membrane_cm, water_content,
%   i0 (A/cm^2) and alpha. Same model as src/pemwe/cell.py.
arguments
    i double {mustBeNonnegative}
    p.temperature (1,1) double {mustBePositive} = 353.15
    p.p_h2 (1,1) double {mustBePositive} = 30
    p.p_o2 (1,1) double {mustBePositive} = 1
    p.membrane_cm (1,1) double {mustBePositive} = 0.0125
    p.water_content (1,1) double {mustBePositive} = 14
    p.i0 (1,1) double {mustBePositive} = 1e-4
    p.alpha (1,1) double {mustBePositive} = 0.5
end
R = 8.314462618; F = 96485.33212; M_H2 = 2.01588e-3; HHV = 39.4;
T = p.temperature;

out.nernst = 1.229 - 0.9e-3*(T - 298.15) + R*T/(2*F)*log(p.p_h2*sqrt(p.p_o2));
out.activation = R*T/(2*p.alpha*F) * log(max(i, p.i0)/p.i0);
sigma = (0.005139*p.water_content - 0.00326) * exp(1268*(1/303.15 - 1/T));
assert(sigma > 0, 'water_content is too low: membrane does not conduct');
out.ohmic = i * p.membrane_cm / sigma;
out.voltage = out.nernst + out.activation + out.ohmic;
out.specific_energy = out.voltage * 2*F/M_H2/3.6e6;   % kWh/kg
out.efficiency_hhv = HHV ./ out.specific_energy;
end
