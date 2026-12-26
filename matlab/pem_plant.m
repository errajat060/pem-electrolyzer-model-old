function result = pem_plant(times, demand, mode, fixedTemperature)
%PEM_PLANT Dynamic model of a complete PEM electrolyzer plant.
%   result = PEM_PLANT(times, demand) simulates stack, water loop and hydrogen
%   line. times is in s, demand is the power in kW (linear between points).
%   result = PEM_PLANT(times, demand, "current") takes a current in A instead
%   (constant until the next point).
%   result = PEM_PLANT(..., true) holds the stack at 80 °C.
%   The result is a table with one row per minute. src/pemwe/plant.py holds the
%   same model. Needs no toolbox.
arguments
    times (:,1) double {mustBeFinite}
    demand (:,1) double {mustBeNonnegative}
    mode (1,1) string {mustBeMember(mode, ["power", "current"])} = "power"
    fixedTemperature (1,1) logical = false
end
if numel(times) ~= numel(demand) || numel(times) < 2 || any(diff(times) <= 0)
    error("times and demand must be equally long, and times must increase.");
end

q = parameters();
start = q.ambient;
if fixedTemperature, start = q.temperatureSet; end
% States: stack and loop temperature, tank level, hydrogen pressure,
%         three controller integrals, pump, supply pump, valve
x = [start; q.ambient; q.levelSet; 1.5*q.atm; 0.05; 0; 0; 0.05; 0; 0];
options = odeset("RelTol", 1e-7, "AbsTol", 1e-8);
rows = {};
for k = 1:numel(times)-1   % one solver run per input interval
    a = times(k); b = times(k+1);
    if mode == "power"
        slope = (demand(k+1) - demand(k))/(b - a);
        signal = @(t) 1000*(demand(k) + slope*(t - a));
    else
        signal = @(t) demand(k);
    end
    points = linspace(a, b, max(round((b - a)/60), 1) + 1);
    if numel(points) == 2, points = [a, (a+b)/2, b]; end
    [t, y] = ode15s(@(t, x) derivatives(t, x, signal, mode, fixedTemperature, q), ...
        points, x, options);
    x = y(end, :).';
    for n = 1:numel(t)
        rows{end+1, 1} = outputs(t(n), y(n, :), signal(t(n)), mode, q); %#ok<AGROW>
    end
end
result = struct2table(vertcat(rows{:}));
end

function q = parameters()
% All model parameters in SI units.
q.R = 8.314462618; q.F = 96485.33212; q.atm = 101325;
q.MH2 = 2.01588e-3; q.MO2 = 31.9988e-3; q.MH2O = 18.01528e-3;   % kg/mol
q.HHV = 285.8e3; q.LHV = 241.8e3;                               % J/mol
q.cp = 4186; q.rho = 1000;                                      % water
% Stack
q.cells = 50; q.area = 0.028; q.membrane = 125e-6;
q.gdlAnode = 25e-6; q.gdlCathode = 250e-6; q.i0 = 1; q.alpha = 0.5;
q.gdlDiffusivity = 7e-6; q.membraneDensity = 2000; q.membraneWeight = 1.1;
q.permeability = 1.58e-18;
q.channelVolume = 0.01^2*8*q.cells*sqrt(q.area);
q.heatCapacity = 1800*q.area*(q.membrane + q.gdlAnode + q.gdlCathode)*q.cells*870 ...
    + q.rho*q.channelVolume*q.cp;
% Water loop
q.coolerUA = 300*15; q.loopVolume = 5e-3; q.tankArea = 0.05;
q.circulationMax = 0.2; q.supplyMax = 0.02;
% Hydrogen line
q.dryerVolume = 1e-4; q.valveArea = pi*0.009^2/4; q.discharge = 0.64;
% Setpoints and surroundings
q.temperatureSet = 353.15; q.levelSet = 0.25; q.pressureSet = 3e6; q.ambient = 293.15;
end

function dx = derivatives(time, x, signal, mode, fixedTemperature, q)
tStack = x(1); tLoop = x(2); level = x(3); pC = x(4);
pump = x(8); supply = x(9); valve = x(10);
[i, cell] = operatingPoint(signal(time), mode, tStack, pC, q);
total = q.cells*q.area;
h2 = i/(2*q.F)*total;                               % mol/s
crossing = cell.waterFlux*total*q.MH2O;             % kg/s
pSat = saturationPressure(tStack);
latent = 2.501e6 - 2361*(tStack - 273.15);
vapourO2 = h2/2*pSat/max(q.atm - pSat, 1e3)*q.MH2O;
vapourH2 = h2*pSat/max(pC - pSat, 1e3)*q.MH2O;

[cmdT, dT] = controller(tStack - q.temperatureSet, x(5), 1, 0.1, 0.05, 1);
[cmdL, dL] = controller(q.levelSet - level, x(6), 100, 1e-3, 0, 1);
[cmdP, dP] = controller((pC - q.pressureSet)/1e6, x(7), 0.1, 0.1, 0, 1);

% Heat: everything above the reaction enthalpy, minus evaporation and cooling
heat = i*total*cell.voltage - h2*q.HHV - (vapourO2 + vapourH2)*latent;
capacity = pump*q.circulationMax*q.cp;              % W/K
dStack = (heat - capacity*(tStack - tLoop))/q.heatCapacity;
if fixedTemperature, dStack = 0; end
makeUp = supply*q.supplyMax;
cooling = capacity*-expm1(-q.coolerUA/capacity)*(tLoop - q.ambient);
loopMass = q.rho*(q.loopVolume + q.tankArea*max(level, 0));
dLoop = (capacity*(tStack - tLoop) - cooling - makeUp*q.cp*(tLoop - q.ambient)) ...
    /(loopMass*q.cp);
dLevel = (makeUp - h2*q.MH2O - vapourO2 - crossing)/(q.rho*q.tankArea);

% Choked flow of hydrogen through the pressure valve
outflow = 0;
if pC > 1.9*q.atm
    outflow = valve*0.6847*q.discharge*q.valveArea*pC*sqrt(1/(q.R*tStack*q.MH2));
end
dPressure = (h2 - outflow)*q.R*tStack/(q.channelVolume + q.dryerVolume);
dx = [dStack; dLoop; dLevel; dPressure; dT; dL; dP; ...
    cmdT - pump; cmdL - supply; (cmdP - valve)/0.1];
end

function [output, dIntegral] = controller(e, integral, kp, ki, low, high)
% PI controller with limits. The integral stops while the output is limited.
raw = kp*e + integral;
output = min(max(raw, low), high);
dIntegral = ki*e;
if (raw > high && e > 0) || (raw < low && e < 0), dIntegral = 0; end
end

function [i, cell] = operatingPoint(demand, mode, t, pC, q)
% Current density in A/m2 and cell state for a current (A) or power (W).
if mode == "current" || demand <= 0
    i = 0;
    if mode == "current", i = max(demand, 0)/q.area; end
    cell = cellState(i, t, pC, q);
    return
end
i = demand/(q.cells*q.area*1.8);
for n = 1:100
    cell = cellState(i, t, pC, q);
    new = demand/(q.cells*q.area*cell.voltage);
    if abs(new - i) <= 1e-11*i
        i = new; cell = cellState(i, t, pC, q);
        return
    end
    i = new;
end
error("No operating point found.");
end

function s = cellState(i, t, pC, q)
% Voltage and water transport of one cell.
pA = q.atm;
pSat = saturationPressure(t);
yA = min(pSat/pA, 1);
yC = min(pSat/pC, 1);     % the cathode gas is saturated
used = i/(2*q.F);
kA = pA*q.gdlDiffusivity/(q.R*t)/q.gdlAnode;
kC = pC*q.gdlDiffusivity/(q.R*t)/q.gdlCathode;
diffusivity = 1.25e-10*exp(2416*(1/303.15 - 1/t));
acid = q.membraneDensity/q.membraneWeight;
viscosity = 8.02e-6 + 4.0e-8*(t - 273.15);          % water vapour, Pa s

flux = 0;                 % no water can flow back from the cathode
if surplus(0) > 0
    flux = fzero(@surplus, [0, yA*kA - used], optimset("TolX", 1e-14));
end
[~, ~, wetA, wetC] = water(flux);
conductivity = 100*(0.005139*max((wetA + wetC)/2, 1) - 0.00326)*exp(1268*(1/303.15 - 1/t));

oxygen = max((1 - yA)*pA, 1)/q.atm;
hydrogen = max((1 - yC)*pC, 1)/q.atm;
s.nernst = 1.229 - 0.9e-3*(t - 298.15) + q.R*t/(2*q.F)*log(hydrogen*sqrt(oxygen));
s.activation = q.R*t/(2*q.alpha*q.F)*log(max(i, q.i0)/q.i0);
s.ohmic = i*q.membrane/conductivity;
s.voltage = s.nernst + s.activation + s.ohmic;
s.waterFlux = flux;
s.waterContent = (wetA + wetC)/2;

    function [yAcl, yCcl, wetA, wetC] = water(flux)
        yAcl = yA - (flux + used)/kA;
        yCcl = yC + flux/kC;
        wetA = membraneWater(max(yAcl*pA/pSat, 0));
        wetC = membraneWater(max(yCcl*pC/pSat, 0));
    end

    function d = surplus(flux)
        [yAcl, yCcl, wetA, wetC] = water(flux);
        diffusion = diffusivity*acid*(wetA - wetC)/q.membrane;
        drag = (0.0029*wetA^2 + 0.05*wetA)*i/q.F;
        upstream = pC*yCcl;
        if pA > pC, upstream = pA*yAcl; end
        pressure = (pA - pC)*q.permeability*upstream/(q.R*t*viscosity*q.membrane);
        d = diffusion + drag + pressure - flux;
    end
end

function p = saturationPressure(t)
% Vapour pressure of water in Pa (Antoine equation).
p = exp(23.1964 - 3816.44/(t - 46.13));
end

function w = membraneWater(a)
% Water molecules per acid group at water activity a (Springer et al.).
if a <= 1
    w = 0.043 + 17.81*a - 39.85*a^2 + 36*a^3;
else
    w = 14.003 + 1.4*(a - 1);
end
end

function s = outputs(time, x, value, mode, q)
[i, cell] = operatingPoint(value, mode, x(1), x(4), q);
total = q.cells*q.area;
h2 = i/(2*q.F)*total;
s.time_s = time;
s.current_A = i*q.area;
s.stack_voltage_V = q.cells*cell.voltage;
s.power_kW = i*total*cell.voltage/1000;
s.heat_kW = max(i*total*cell.voltage - h2*q.HHV, 0)/1000;
s.h2_g_s = 1000*h2*q.MH2;
s.o2_g_s = 1000*h2/2*q.MO2;
s.water_used_g_s = 1000*h2*q.MH2O;
s.water_crossing_g_s = 1000*cell.waterFlux*total*q.MH2O;
s.efficiency_hhv = NaN; s.efficiency_lhv = NaN;
if i > 0
    s.efficiency_hhv = q.HHV/(2*q.F)/cell.voltage;
    s.efficiency_lhv = q.LHV/(2*q.F)/cell.voltage;
end
s.stack_C = x(1) - 273.15;
s.loop_C = x(2) - 273.15;
s.level_m = x(3);
s.h2_bar = x(4)/1e5;
end
