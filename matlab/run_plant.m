%RUN_PLANT Simulate load steps, a solar day and a wind day, and plot them.
%   Writes data/plant_matlab.csv with every tenth row. The Python tests compare
%   their own results with this file.
root = fileparts(fileparts(mfilename("fullpath")));
hours = (0:23).'*3600;
solar = [0 0 0 0 0 0 0.57 13.1 44.9 74.5 96.4 100 97.5 89.5 65.8 34 7.61 0 0 0 0 0 0 0].';
wind = [20 18 15 12 10 15 30 35 25 20 25 35 28 35 25 20 15 25 15 25 15 20 25 20].';

cases = {
    "steps", pem_plant([0 1200 2400 3600], [2000 1000 2000 2000], "current", true)
    "solar", pem_plant(hours, solar)
    "wind",  pem_plant(hours, wind)
    };

figure("Name", "PEM electrolyzer plant", "Position", [40 60 1300 720]);
layout = tiledlayout(4, 3, "TileSpacing", "compact");
title(layout, "PEM electrolyzer plant: load steps, solar day and wind day");
names = ["power_kW", "h2_g_s", "stack_voltage_V", "stack_C"];
labels = ["Power (kW)", "Hydrogen (g/s)", "Stack voltage (V)", "Stack temperature (°C)"];
all = table();
for row = 1:4
    for c = 1:3
        r = cases{c, 2};
        nexttile; plot(r.time_s/3600, r.(names(row)), "LineWidth", 1.5); grid on
        if c == 1, ylabel(labels(row)); end
        if row == 1, title(cases{c, 1}); end
        if row == 4, xlabel("Time (h)"); end
    end
end
for c = 1:3
    r = cases{c, 2};
    kg = trapz(r.time_s, r.h2_g_s)/1000;
    kwh = trapz(r.time_s, r.power_kW)/3600;
    fprintf("%-6s %6.2f kg hydrogen from %5.0f kWh, voltage up to %5.1f V\n", ...
        cases{c, 1}, kg, kwh, max(r.stack_voltage_V));
    part = r(1:10:end, :);
    part = addvars(part, repmat(cases{c, 1}, height(part), 1), ...
        'Before', 1, 'NewVariableNames', "case");
    all = [all; part]; %#ok<AGROW>
end
writetable(all, fullfile(root, "data", "plant_matlab.csv"));
