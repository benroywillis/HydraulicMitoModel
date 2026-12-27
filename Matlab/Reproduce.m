function Reproduce()
% Reproduce every figure and table of the manuscript that comes from the model.
%
%   cd Matlab
%   Reproduce
%
% Runs the original scripts in Flux and Power, then writes to results/matlab,
% next to the Matlab and Python folders:
%   *.png       the figures
%   *.csv       the tables, with more digits than the manuscript prints
%   Checks.csv  every number the manuscript prints, beside the model's
%   workbooks   what each script would have written to its Excel workbook
%
% Works in Matlab and in GNU Octave (free), on any system, without Excel or
% toolboxes. The stored workbooks are not changed: the NoExcel folder replaces
% xlsread and xlswrite while this runs.
%
% The manuscript's numbers are in ManuscriptValues.csv. Python/Reproduce.py does
% the same from the Python version, so keep the names of tables, rows and
% columns alike.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
out = fullfile(root, 'results', 'matlab');
make_folder(fullfile(root, 'results'));
make_folder(out);
make_folder(fullfile(out, 'workbooks'));

old_path = path;
old_visible = get(0, 'DefaultFigureVisible');
old_warnings = warning;
restore = onCleanup(@() put_back(old_path, old_visible, old_warnings, pwd));
warning('off', 'all');   % both programs warn that NoExcel hides xlsread and xlswrite
addpath(fullfile(here, 'NoExcel'));
if exist('OCTAVE_VERSION', 'builtin')
    addpath(fullfile(here, 'Octave'));
end
setenv('HYDRAULIC_WORKBOOK_FOLDER', fullfile(out, 'workbooks'));
set(0, 'DefaultFigureVisible', 'off');

%% Run the scripts. The last column is the length of each stage (sec).
sprint = [180 1 1.5 2.5 5 5 5 10 30 30];
runs.pro    = run_script(here, 'Flux',  'A_ProExFlux3min',      180*ones(1,5));
runs.no_cho = run_script(here, 'Flux',  'A_ProExFlux3minNoCHO', 180*ones(1,5));
runs.helge  = run_script(here, 'Flux',  'A_ProExFlux6min',      360*ones(1,5));
runs.s8b    = run_script(here, 'Flux',  'S8bFlux',              360*ones(1,5));
runs.flux   = run_script(here, 'Flux',  'Vmax90secFlux',        sprint);
runs.power  = run_script(here, 'Power', 'Vmax90secPower',       sprint);
runs.kin_flux  = run_script(here, 'Flux',  'KineticsFlux',      360*ones(1,10));
runs.kin_power = run_script(here, 'Power', 'Kinetics_Power',    360*ones(1,10));

%% Fits: which values are fixed and which are fitted follows each Excel sheet.
% NaN marks a value for the fit to find.
for m = {'flux', 'power'}
    r = runs.(m{1});
    t = r.t_end - r.t_end(1);
    fits.(m{1}).Jva  = fit(t, r.J_end(:,4), r.J_end(1,4), 1200);
    fits.(m{1}).Jbox = fit(t, r.J_end(:,1), r.J_end(1,1), NaN);
    fits.(m{1}).Jpdh = fit(t, r.J_end(:,2), r.J_end(1,2), NaN);
end
DG = 9.806*runs.flux.x_end(:,5);
fits.flux.DGATP = fit(t, DG, DG(1), DG(end));
DG = 9.806*runs.power.x_end(:,5);
fits.power.DGATP = fit(t, DG, DG(1), 51.991);
% the resting Jck is not part of the exercise response
fits.flux.Jck  = fit(t(2:end), runs.flux.J_end(2:end,7), NaN, 0);
fits.power.Jck = fit(t(2:end), runs.power.J_end(2:end,7), 817, 0);

tables = make_tables(runs, fits);
for i = 1:numel(tables)
    write_table(fullfile(out, [strrep(tables{i}.name, ' ', '') '.csv']), tables{i});
end
make_figures(out, runs, fits);
check(fullfile(root, 'ManuscriptValues.csv'), fullfile(out, 'Checks.csv'), tables);
fprintf('\nFigures, tables and Checks.csv are in %s\n', out);
end


%% ------------------------------------------------------------- running scripts

function r = run_script(here, folder, name, durations)
% Run one of the original scripts and keep its results.
fprintf('Running %s...\n', name);
addpath(fullfile(here, folder));
cd(fullfile(here, folder));
[t, x, J, r.J_end] = script_results(name);
close all;
r.t = t(:);
r.x = x;
r.J = J;
r.t_end = cumsum(durations(:));
r.x_end = zeros(numel(durations), 6);
for i = 1:numel(durations)
    [~, k] = min(abs(r.t - r.t_end(i)));
    r.x_end(i,:) = r.x(k,:);
end
end

function [t, x, J_continuous, Jarray] = script_results(name)
% The scripts begin with "clear", so nothing else may live in this function.
t = []; x = []; J_continuous = []; Jarray = [];
evalc(name);   % evalc hides the timing messages
end

function put_back(old_path, old_visible, old_warnings, old_folder)
cd(old_folder);
path(old_path);
set(0, 'DefaultFigureVisible', old_visible);
warning(old_warnings);
end

function make_folder(name)
if ~exist(name, 'dir')
    mkdir(name);
end
end


%% ---------------------------------------------------------------- calculations

function W = watts(flow, level)
% Power of a flow (mL/sec) falling from a level (m).
W = flow.*level*9806/1e6;
end

function nG = conductance(flow, before, after)
% From a flow (mL/sec) and the levels (m) at each end of its pipe.
nG = flow*1000./(9806*(before - after));
end

function C = oxphos_conductance(r)
x = r.x_end; J = r.J_end;
fuel = conductance(J(:,1), x(:,1), x(:,3)) + conductance(J(:,2), x(:,2), x(:,3));
C = 1./(1./fuel + 1./conductance(J(:,3), x(:,3), x(:,4)) + 1./conductance(J(:,4), x(:,4), x(:,5)));
end

function v = fuel_table(r)
% Tables 9A, 9B and S8b.
ATP = r.x_end(:,5);
v = [r.J_end(:,[1 2 4]) ATP ATP*9.806 watts(r.J_end(:,4), ATP)];
end

function v = efficiency_table(r)
% Table 11. Efficiency = power conserved as ATP / (conserved + lost in the drop to the ATP tank).
x = r.x_end; J = r.J_end; ATP = x(:,5);
ck = watts(J(:,7), ATP);
oxphos = watts(J(:,4), ATP);
ck_lost = watts(J(:,7), x(:,6) - ATP);
oxphos_lost = watts(J(:,1), x(:,1) - ATP) + watts(J(:,2), x(:,2) - ATP);
both = ck + oxphos;
v = [ck oxphos both ck./(ck + ck_lost) oxphos./(oxphos + oxphos_lost) both./(both + ck_lost + oxphos_lost)];
end

function RQ = fuel_rq(r)
RQ = (0.7*r.J_end(:,1) + r.J_end(:,2))./(r.J_end(:,1) + r.J_end(:,2));
end

function p = ck_peaks(r)
% Largest CK flow after each change of demand: rows are exercise stages, columns ON and OFF.
p = zeros(4, 2);
for i = 1:8
    use = r.t > 360*i & r.t <= 360*(i + 1);
    p(ceil(i/2), 2 - mod(i, 2)) = max(abs(r.J(use,7)));
end
end

function [t, y] = pcr_level(r, start)
% PCR level over the 360 sec after start, at every 30th solver step.
every = (1:30:numel(r.t))';
use = every(r.t(every) > start & r.t(every) < start + 360);
[~, k] = min(abs(r.t_end - start));
t = [0; r.t(use) - start];
y = [r.x_end(k,6); r.x(use,6)];
end

function f = fit_pcr_level(r, start)
[t, y] = pcr_level(r, start);
f = fit(t, y, y(1), y(end-1));   % the sheets take the next-to-last row as the steady state
end

function f = fit_ck_flux(r, start)
% Without the first second, when Jck is still rising to its peak.
every = (1:30:numel(r.t))';
use = every(r.t(every) >= start + 1 & r.t(every) < start + 360);
f = fit(r.t(use) - start, r.J(use,7), NaN, 0);
end

function f = fit(t, y, J0, Jss)
% Least-squares fit of J0 + (Jss - J0)*(1 - exp(-t/tau)). J0 and Jss are fitted if NaN.
% For a given tau the best J0 and Jss follow by linear algebra, so only tau needs a search.
taus = logspace(0, 3, 200);
errors = zeros(size(taus));
for i = 1:numel(taus)
    errors(i) = fit_error(taus(i), t, y, J0, Jss);
end
[~, i] = min(errors);
low = taus(max(i - 1, 1));
high = taus(min(i + 1, numel(taus)));
f.tau = fminbnd(@(tau) fit_error(tau, t, y, J0, Jss), low, high, optimset('TolX', 1e-9));
[sse, f.J0, f.Jss] = fit_error(f.tau, t, y, J0, Jss);
spread = sum((y - mean(y)).^2);
f.R2 = spread/(spread + sse);   % as the Excel sheets define it
end

function [sse, J0, Jss] = fit_error(tau, t, y, J0, Jss)
e = exp(-t/tau);
if isnan(J0)
    J0 = e\(y - Jss*(1 - e));
elseif isnan(Jss)
    Jss = (1 - e)\(y - J0*e);
end
sse = sum((J0*e + Jss*(1 - e) - y).^2);
end

function row = response(f)
row = [f.J0 f.tau 60/f.tau f.R2 log(2)*f.tau];
end

function v = recoveries(r)
v = zeros(4, 5);
for i = 1:4
    f = fit_pcr_level(r, 720*i);
    v(i,:) = [f.tau f.R2 f.J0 f.Jss f.Jss-f.J0];
end
end


%% ---------------------------------------------------------------------- tables

function T = table_of(name, columns, rows, values)
if isnumeric(rows)
    rows = arrayfun(@(n) sprintf('%g', n), rows, 'UniformOutput', false);
end
T = struct('name', name, 'columns', {columns}, 'rows', {rows}, 'values', values);
end

function tables = make_tables(runs, fits)
pro = runs.pro;
Vmax = [3 25 50 75 100];
FAT  = watts(pro.J_end(5,1), pro.x_end(5,1));
CHO  = watts(pro.J_end(5,2), pro.x_end(5,2));
MITO = watts(pro.J_end(5,4), pro.x_end(5,5));
Po = 28;   % ergometer power at VO2max (W)

fuel = {'Jbox', 'Jpdh', 'Jva', 'ATP (m)', 'ATP (J/L)', 'P_MITO (W)'};
kinetics = {'J0', 'tau (sec)', 'k (1/min)', 'R2', 'half time (sec)'};
recovery = {'tau (sec)', 'R2', 'PCr0 (m)', 'PCrss (m)', 'dPCr (m)'};

tables = {
    table_of('Figure 6', {'RQ'}, [3 25 65 85 100], fuel_rq(runs.helge))
    table_of('Figure 7', {'level (m)'}, {'NADH at rest', 'ATP at VO2max'}, [pro.x_end(1,3); pro.x_end(5,5)])
    table_of('Table 7', {'OxPhos conductance (nG)'}, Vmax, oxphos_conductance(pro))
    table_of('Table 8', {'flow (mL/sec)', 'power (W)'}, {'BOX', 'CHO', 'ATP'}, ...
             [pro.J_end(5,1) FAT; pro.J_end(5,2) CHO; pro.J_end(5,4) MITO])
    table_of('S7', {'value'}, {'CHO flow (mL/sec)', 'FAT power (W)', 'CHO power (W)', 'Total fuel power (W)', ...
             'P_MITO (W)', 'OxPhos efficiency', 'Contractile efficiency', 'Mechanical efficiency'}, ...
             [pro.J_end(5,2); FAT; CHO; FAT+CHO; MITO; MITO/(FAT+CHO); Po/MITO; Po/(FAT+CHO)])
    table_of('Table 9A', fuel, Vmax, fuel_table(pro))
    table_of('Table 9B', fuel, Vmax, fuel_table(runs.no_cho))
    table_of('Table 11', {'P_CK (W)', 'P_OxPhos (W)', 'P combined (W)', 'Eff CK', 'Eff OxPhos', 'Eff combined'}, ...
             (runs.flux.t_end - 180)', efficiency_table(runs.flux))
    table_of('Table 12A', recovery, 1:4, recoveries(runs.kin_flux))
    table_of('Table 12B', recovery, 1:4, recoveries(runs.kin_power))
    table_of('Figure 14', kinetics, {'Jva', 'Jck'}, [response(fits.flux.Jva); response(fits.flux.Jck)])
    table_of('Figure 17', kinetics, {'Jva', 'Jck'}, [response(fits.power.Jva); response(fits.power.Jck)])
    table_of('S8b', fuel, Vmax, fuel_table(runs.s8b))
    table_of('S9a', kinetics, {'Flux DGATP', 'Power DGATP'}, [response(fits.flux.DGATP); response(fits.power.DGATP)])
    table_of('S9b', {'tau (sec)', 'R2'}, {'Flux Jbox', 'Flux Jpdh', 'Power Jbox', 'Power Jpdh'}, ...
             [fits.flux.Jbox.tau fits.flux.Jbox.R2; fits.flux.Jpdh.tau fits.flux.Jpdh.R2; ...
              fits.power.Jbox.tau fits.power.Jbox.R2; fits.power.Jpdh.tau fits.power.Jpdh.R2])
    table_of('S9c', {'flux ON', 'flux OFF', 'power ON', 'power OFF'}, 1:4, ...
             [ck_peaks(runs.kin_flux) ck_peaks(runs.kin_power)])
};

rows = {}; values = [];
models = {'KineticsFlux', runs.kin_flux; 'KineticsPower', runs.kin_power};
fitters = {'PCR level', @fit_pcr_level; 'Jck', @fit_ck_flux};
for m = 1:2
    for q = 1:2
        for i = 1:4
            on  = fitters{q,2}(models{m,2}, 720*i - 360);
            off = fitters{q,2}(models{m,2}, 720*i);
            rows{end+1} = sprintf('%s %s stage %d', models{m,1}, fitters{q,1}, i); %#ok<AGROW>
            values(end+1,:) = [on.tau off.tau on.tau/off.tau]; %#ok<AGROW>
        end
    end
end
tables{end+1} = table_of('S9c tau', {'ON tau (sec)', 'OFF tau (sec)', 'ON/OFF'}, rows, values);
end

function write_table(filename, T)
f = fopen(filename, 'w');
fprintf(f, ',%s', T.columns{:});
fprintf(f, '\n');
for i = 1:numel(T.rows)
    fprintf(f, '%s', T.rows{i});
    fprintf(f, ',%.8g', T.values(i,:));
    fprintf(f, '\n');
end
fclose(f);
end


%% --------------------------------------------------------------------- figures

function p = panel(name, ylab, xlab, yl, varargin)
% varargin: x, y, line style and legend label of each series
p = struct('name', name, 'ylab', ylab, 'xlab', xlab, 'yl', yl, 'series', {varargin}, ...
           'note', '', 'reverse', false, 'key', [0.64 0.60]);
end

function draw(out, name, panels, columns)
styles.line  = {'Color', [0.10 0.10 0.10], 'LineWidth', 1.5};
styles.dots  = {'Color', [0.10 0.10 0.10], 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 5};
styles.sim   = [styles.dots {'MarkerFaceColor', [0.10 0.10 0.10]}];
styles.fit   = {'Color', [0.93 0.27 0.28], 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 7, 'LineWidth', 1.2};
styles.helge = {'Color', [0.93 0.27 0.28], 'LineStyle', 'none', 'Marker', '.', 'MarkerSize', 12};
styles.atp   = {'Color', [0.42 0.30 0.89], 'LineWidth', 1.5};
styles.va    = {'Color', [0.93 0.27 0.28], 'LineWidth', 1.5};
styles.ck    = {'Color', [0.10 0.10 0.10], 'LineWidth', 1.5, 'LineStyle', '--'};

rows = ceil(numel(panels)/columns);
fig = figure('Visible', 'off', 'PaperUnits', 'inches', 'PaperPosition', [0 0 3.3*columns 2.9*rows]);
if exist('OCTAVE_VERSION', 'builtin') && any(strcmp(available_graphics_toolkits(), 'gnuplot'))
    graphics_toolkit(fig, 'gnuplot');   % Octave's others cannot always print a hidden figure
end
for i = 1:numel(panels)
    p = panels{i};
    column = mod(i - 1, columns);
    row = ceil(i/columns);
    ax = axes('Parent', fig, 'Position', [(column + 0.22)/columns, 1 - (row - 0.2)/rows, 0.7/columns, 0.64/rows]);
    hold(ax, 'on');
    for s = 1:4:numel(p.series)
        plot(ax, p.series{s}, p.series{s+1}, styles.(p.series{s+2}){:});
    end
    title(ax, p.name, 'FontWeight', 'normal');
    xlabel(ax, p.xlab);
    ylabel(ax, p.ylab);
    ylim(ax, p.yl);
    set(ax, 'YGrid', 'on', 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1, 'Box', 'off', 'FontSize', 8);
    if p.reverse
        set(ax, 'XDir', 'reverse');
    end
    if ~isempty(p.series{4})
        draw_key(ax, p, styles);
    end
    if ~isempty(p.note)
        text(0.97, 0.22, p.note, 'Parent', ax, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'FontSize', 8);
    end
end
print(fig, fullfile(out, [strrep(name, ' ', '') '.png']), '-dpng', '-r150');
close(fig);
end

function draw_key(ax, p, styles)
% Draw the key by hand, because Octave leaves legends out of some printed figures.
% p.key is the position of its first line, as a fraction of the axes.
xl = xlim(ax);
xlim(ax, xl);
for s = 1:4:numel(p.series)
    height = p.key(2) - 0.08*(s - 1)/4;
    x = xl(1) + diff(xl)*(p.key(1) + [0 0.05 0.1]);
    if ~any(strcmp(p.series{s+2}, {'line', 'atp', 'va', 'ck'}))
        x = x(2);   % one marker
    end
    plot(ax, x, repmat(p.yl(1) + diff(p.yl)*height, size(x)), styles.(p.series{s+2}){:});
    text(xl(1) + diff(xl)*(p.key(1) + 0.13), p.yl(1) + diff(p.yl)*height, p.series{s+3}, 'Parent', ax, 'FontSize', 8);
end
end

function p = flow_panels(r, flows, ends)
% At the end of each stage if ends is true, otherwise at every solver step.
names = {'Jbox', 'Jpdh', 'Jetc', 'Jva', 'Jhl', 'Jso', 'Jck', 'Jatp'};
t = r.t; J = r.J; style = 'line';
if ends
    t = r.t_end; J = r.J_end; style = 'dots';
end
p = cell(1, numel(flows));
for i = 1:numel(flows)
    p{i} = panel(names{flows(i)}, 'mL H2O/sec', 'Time (sec)', [0 1250], t, J(:,flows(i)), style, '');
end
end

function p = level_panels(r, tanks, low, start)
names = {'FAT', 'CHO', 'NADH', 'PMF', 'ATP', 'PCR'};
use = r.t >= start;
p = cell(1, numel(tanks));
for i = 1:numel(tanks)
    p{i} = panel(names{tanks(i)}, 'm', 'Time (sec)', [low 8.5], r.t(use), r.x(use,tanks(i)), 'line', '');
end
end

function p = fit_panel(r, f, quantity, column, first, yl)
t = r.t_end(first:end) - 180;
y = f.J0 + (f.Jss - f.J0)*(1 - exp(-t/f.tau));
p = panel(quantity, 'mL H2O/sec', 'Exercise time (sec)', yl, ...
          t, r.J_end(first:end,column), 'sim', 'Sim', t, y, 'fit', 'Fit');
p.note = sprintf('tau = %.1f sec, R2 = %.3f', f.tau, f.R2);
end

function p = supply_and_demand(name, ylab, letter, yl, t, demand, mito, ck)
p = panel(name, ylab, 'Exercise time (sec)', yl, t, demand, 'atp', [letter 'atp'], ...
          t, mito, 'va', [letter 'va'], t, ck, 'ck', [letter 'ck']);
end

function make_figures(out, runs, fits)
helge = [3 25 65 85 100];
p = panel('Fuel selection', 'RQ', '% of Vmax', [0.7 1], helge, fuel_rq(runs.helge), 'dots', 'Model', ...
          helge(1:4), [0.82 0.83 0.88 0.91], 'helge', 'Helge et al.');
p.key = [0.05 0.93];
draw(out, 'Figure 6', {p}, 1);
draw(out, 'Figure 7',  [flow_panels(runs.pro, [8 1 2 4], false) level_panels(runs.pro, 3:6, 5, 0)], 4);
draw(out, 'Figure 10', [flow_panels(runs.no_cho, [8 1 2 4], false) level_panels(runs.no_cho, 3:6, 3, 0)], 4);

r = runs.flux;
both = panel('Jva + Jck', 'mL H2O/sec', 'Time (sec)', [0 1250], r.t_end, r.J_end(:,4) + r.J_end(:,7), 'dots', '');
draw(out, 'Figure 12', [flow_panels(r, [8 4 7], true) {both} level_panels(r, 3:6, 5, 130)], 4);

t = r.t_end(2:end) - 180;
oxphos = 9806*(r.x_end(2:end,3) - r.x_end(2:end,5));
ck = 9806*(r.x_end(2:end,6) - r.x_end(2:end,5));
ylab = 'Disequilibrium (Pa or J)';
draw(out, 'Figure 13', { ...
    panel('Both pathways', ylab, 'Exercise time (sec)', [0 25000], t, oxphos, 'sim', 'NADH - ATP', t, ck, 'fit', 'PCR - ATP'), ...
    panel('PCR - ATP', ylab, 'Exercise time (sec)', [0 300], t, ck, 'fit', '')}, 2);

names = {'flux', 'Figure 14', 'Figure 15'; 'power', 'Figure 17', 'Figure 16'};
for i = 1:2
    r = runs.(names{i,1}); f = fits.(names{i,1});
    draw(out, names{i,2}, {fit_panel(r, f.Jva, 'Jva', 4, 1, [0 1250]), fit_panel(r, f.Jck, 'Jck', 7, 2, [0 1250])}, 2);
    J = r.J_end(2:end,:); ATP = r.x_end(2:end,5);
    draw(out, names{i,3}, { ...
        supply_and_demand('ATP flow', 'mL H2O/sec', 'J', [0 1250], t, J(:,8), J(:,4), J(:,7)), ...
        supply_and_demand('ATP power', 'W', 'P', [0 90], t, watts(J(:,8), ATP), watts(J(:,4), ATP), watts(J(:,7), ATP))}, 2);
end

% Fraction to which an ATP level opens the PDH pipe (S3b) and the VA pipe (S4)
param = xlsread(fullfile(fileparts(mfilename('fullpath')), 'Flux', 'LoadingFlux.xlsx'), 'H3:H16');
global iFAT iCHO iNADH iPMF iATP iPCR   % FluxesFlux reads the tank positions from these
iFAT = 1; iCHO = 2; iNADH = 3; iPMF = 4; iATP = 5; iPCR = 6;
levels = linspace(7.8, 5.2, 53)';   % the PDH polynomial passes 1 just below 5.2 m
act = zeros(numel(levels), 2);
for i = 1:numel(levels)
    J = FluxesFlux([8.1 10 8 9 levels(i) levels(i)], param);
    act(i,:) = [J(2)/1e6/(9806*(10 - 8)*param(2)) J(4)/1e6/(9806*(9 - levels(i))*param(4))];
end
p = {panel('PDH activation', 'Fraction of maximum', 'ATP level (m)', [0 1], levels, act(:,1), 'line', ''), ...
     panel('VA activation',  'Fraction of maximum', 'ATP level (m)', [0 1], levels, act(:,2), 'line', '')};
p{1}.reverse = true; p{2}.reverse = true;
draw(out, 'S3b and S4', p, 2);

r = runs.helge;
draw(out, 'S6', [level_panels(r, 5, 5, 0) flow_panels(r, 2, true) level_panels(r, 3, 5, 0) flow_panels(r, 1, true)], 4);
draw(out, 'S8b', [flow_panels(runs.s8b, 1:4, true) level_panels(runs.s8b, 3:6, 4, 0)], 4);

p = {};
names = {'flux', 'Flux model'; 'power', 'Power model'};
for i = 1:2
    r = runs.(names{i,1}); f = fits.(names{i,1});
    use = r.t > 180;
    p = [p {supply_and_demand(names{i,2}, 'mL H2O/sec', 'J', [0 1250], r.t(use) - 180, r.J(use,8), r.J(use,4), r.J(use,7)), ...
            fit_panel(r, f.Jbox, 'Jbox', 1, 1, [0 400]), fit_panel(r, f.Jpdh, 'Jpdh', 2, 1, [0 1000])}]; %#ok<AGROW>
end
draw(out, 'S9b', p, 3);
draw(out, 'S9c', { ...
    panel('Flux model',  'Jck (mL H2O/sec)', 'Time (sec)', [-1250 1250], runs.kin_flux.t,  runs.kin_flux.J(:,7),  'line', ''), ...
    panel('Power model', 'Jck (mL H2O/sec)', 'Time (sec)', [-1250 1250], runs.kin_power.t, runs.kin_power.J(:,7), 'line', '')}, 2);
end


%% ---------------------------------------------------------------------- checks

function check(values_file, checks_file, tables)
% Compare each number the manuscript prints with the model's.
lines = strsplit(strtrim(strrep(fileread(values_file), char(13), '')), char(10));
names = cellfun(@(T) T.name, tables, 'UniformOutput', false);
kinds = {'match', 'last digit', 'DIFFERS'};
counts = zeros(numel(tables), 3);
differs = {};

f = fopen(checks_file, 'w');
fprintf(f, 'element,row,column,manuscript,model,status\n');
for i = 2:numel(lines)
    c = strsplit(lines{i}, ',');
    n = find(strcmp(names, c{1}));
    T = tables{n};
    value = T.values(strcmp(T.rows, c{2}), strcmp(T.columns, c{3}));
    dot = find(c{4} == '.');
    digits = 0;
    if ~isempty(dot)
        digits = numel(c{4}) - dot;
    end
    off = abs(value - str2double(c{4}))*10^digits;   % in units of the last printed digit
    kind = 1 + (off > 0.5 + 1e-9) + (off > 1.5);
    counts(n,kind) = counts(n,kind) + 1;
    fprintf(f, '%s,%.8g,%s\n', lines{i}, value, kinds{kind});
    if kind == 3
        differs{end+1} = sprintf('  %-10s %-36s manuscript %8s   model %.5g', c{1}, [c{2} ', ' c{3}], c{4}, value); %#ok<AGROW>
    end
end
fclose(f);

fprintf('\n%-12s%8s%8s%12s%9s\n', 'element', 'numbers', kinds{:});
for n = find(sum(counts, 2) > 0)'
    fprintf('%-12s%8d%8d%12d%9d\n', names{n}, sum(counts(n,:)), counts(n,:));
end
if ~isempty(differs)
    fprintf('\nNumbers that differ from the manuscript by more than one in the last digit:\n');
    fprintf('%s\n', differs{:});
end
end
