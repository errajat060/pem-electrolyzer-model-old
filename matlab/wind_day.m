% 24-hour wind day with a 50-cell, 280 cm^2 stack, solved with fzero.
% Same case as examples/parameter_study.py.
wind_kW = [20 18 15 12 10 15 30 35 25 20 25 35 28 35 25 20 15 25 15 25 15 20 25 20]';
cells = 50; area = 280; F = 96485.33212; M_H2 = 2.01588e-3;

i = zeros(24, 1);
for h = 1:24
    power_gap = @(x) cells*area*x*pem_cell(x).voltage/1000 - wind_kW(h);
    i(h) = fzero(power_gap, [0 5], optimset('TolX', 1e-13));
end
cell_result = pem_cell(i);
hydrogen = 1000*M_H2*cells*area*i/(2*F);              % g/s
fprintf('Wind day: %.2f kg hydrogen from %.0f kWh, HHV efficiency %.1f%% to %.1f%%\n', ...
    3.6*sum(hydrogen), sum(wind_kW), 100*min(cell_result.efficiency_hhv), ...
    100*max(cell_result.efficiency_hhv));

figure('Color', 'w');
subplot(2,1,1); bar(0:23, wind_kW); ylabel('Wind power (kW)'); grid on
subplot(2,1,2); plot(0:23, hydrogen, '-o', 'LineWidth', 1.5);
xlabel('Hour'); ylabel('Hydrogen (g/s)'); grid on
