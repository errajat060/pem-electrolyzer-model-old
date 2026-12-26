% Parameter study: temperature, membrane thickness and exchange current density.
% Writes data/matlab_results.csv, which tests/test_matlab.py compares with Python.
here = fileparts(mfilename('fullpath'));
i = (0:0.1:2)';
cases = {
    "base",        {}
    "T60",         {'temperature', 333.15}
    "T90",         {'temperature', 363.15}
    "membrane62",  {'membrane_cm', 0.00625}
    "membrane162", {'membrane_cm', 0.01625}
    "i0_low",      {'i0', 0.7e-4}
    "i0_high",     {'i0', 1.3e-4}
    };
results = table(i, 'VariableNames', "current_density");
for k = 1:size(cases, 1)
    r = pem_cell(i, cases{k, 2}{:});
    results.(cases{k, 1}) = r.voltage;
end
writetable(results, fullfile(here, '..', 'data', 'matlab_results.csv'));
disp(results([2 11 21], :));
