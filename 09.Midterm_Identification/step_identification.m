% step_identification.m
% Regenerates the step-test figures (white background) for cpc_drug.mdl, computes RMSE
% of the graphically identified models, and writes a CSV summary.
clear; clc; close all;

here   = fileparts(mfilename('fullpath'));
figDir = fullfile(here, 'figs'); if ~exist(figDir, 'dir'), mkdir(figDir); end
mdlDir = fullfile(fileparts(here), '03.Simulink_Models'); addpath(mdlDir);
mdl = 'cpc_drug';
load_system(fullfile(mdlDir, [mdl '.mdl']));
steps  = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'Step');
blkSNP = steps{contains(steps, 'Nitroprusside')};
blkDPM = steps{contains(steps, 'Dopamine')};
set_param(mdl, 'StopTime', '20');

t0 = 1; du = 2;
TEAL = [15 139 141]/255; SLATE = [90 107 123]/255; GRAY = [150 150 150]/255; INK = [43 43 43]/255;
FONT = 'Arial';

% Graphically identified parameters [K tau theta] (tau, theta in min)
P.G11 = [-5.990 0.684 1.086];  P.G21 = [11.977 0.683 1.092];
P.G12 = [ 3.010 2.141 2.157];  P.G22 = [ 4.993 5.218 2.153];
fopdt = @(p, t) p(1)*du*(1 - exp(-max(t - t0 - p(3), 0)/p(2)));

% ---------- three runs: baseline (no drug), SNP step, DPM step ----------
runs = {'base', 0, 0; 'SNP', du, 0; 'DPM', 0, du};
D = struct();
for r = 1:3
    set_param(blkSNP, 'Time', num2str(t0), 'Before', '0', 'After', num2str(runs{r,2}));
    set_param(blkDPM, 'Time', num2str(t0), 'Before', '0', 'After', num2str(runs{r,3}));
    out = sim(mdl, 'ReturnWorkspaceOutputs', 'on');
    t = out.get('t'); t = t(:);
    d.t = t; d.MAP = reshape(out.get('MAP'), [], 1); d.CO = reshape(out.get('CO'), [], 1);
    d.SNP = runs{r,2}*(t >= t0); d.DPM = runs{r,3}*(t >= t0);
    D.(runs{r,1}) = d;
    writetable(table(t, d.SNP, d.DPM, d.MAP, d.CO, 'VariableNames', ...
        {'time_min','SNP_ugkgmin','DPM_ugkgmin','MAP_mmHg','CO_mlkgmin'}), ...
        fullfile(here, sprintf('data_%s.csv', runs{r,1})));
end
close_system(mdl, 0);

% ---------- figure 1: baseline ----------
d = D.base;
f = newfig(1600, 900);
ax = subplot(2,1,1); plot(d.t, d.MAP, 'Color', TEAL, 'LineWidth', 1.4); styl(ax, 'MAP (mmHg)', [116 124]);
title(ax, 'MAP - no infusion (SNP = DPM = 0)', 'FontName', FONT, 'Color', INK);
ax = subplot(2,1,2); plot(d.t, d.CO, 'Color', SLATE, 'LineWidth', 1.4); styl(ax, 'CO (mL/kg/min)', [126 134]);
title(ax, 'CO - no infusion (SNP = DPM = 0)', 'FontName', FONT, 'Color', INK);
xlabel(ax, 'Time (min)'); savefig2(f, figDir, 'fig_baseline');

% ---------- figures 2-3: raw step responses ----------
for nm = {'SNP', 'DPM'}
    n = nm{1}; d = D.(n);
    f = newfig(1600, 1000);
    ax = subplot(3,1,1); stairs(d.t, d.(n), 'Color', INK, 'LineWidth', 1.6);
    styl(ax, [n ' (\mug/kg/min)'], [-0.3 2.5]);
    title(ax, sprintf('%s step 0 -> %d (t = %d min), other drug = 0', n, du, t0), 'FontName', FONT, 'Color', INK);
    ax = subplot(3,1,2); plot(d.t, d.MAP, 'Color', TEAL, 'LineWidth', 1.4); styl(ax, 'MAP (mmHg)', []);
    ax = subplot(3,1,3); plot(d.t, d.CO, 'Color', SLATE, 'LineWidth', 1.4); styl(ax, 'CO (mL/kg/min)', []);
    xlabel(ax, 'Time (min)'); savefig2(f, figDir, ['fig_step_' n]);
end

% ---------- figures 4-7: measured vs identified model, per path ----------
paths = {'G11','SNP','MAP','MAP (mmHg)', 120; 'G21','SNP','CO','CO (mL/kg/min)', 130;
         'G12','DPM','MAP','MAP (mmHg)', 120; 'G22','DPM','CO','CO (mL/kg/min)', 130};
fid = fopen(fullfile(here, 'fit_summary.csv'), 'w');
fprintf(fid, 'path,input,output,K,tau_min,theta_min,y0,RMSE,noise_std,RMSE_over_span_pct\n');
for i = 1:4
    [g, n, y, ylab] = paths{i,1:4};
    d = D.(n); yy = d.(y); y0 = mean(yy(d.t < t0));
    p = P.(g); ym = y0 + fopdt(p, d.t);
    rmse = sqrt(mean((yy - ym).^2));
    noise = std(yy(d.t > t0 + p(3) + 5*p(2)) - ym(d.t > t0 + p(3) + 5*p(2)));
    span = abs(p(1)*du);
    fprintf(fid, '%s,%s,%s,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.2f\n', g, n, y, p, y0, rmse, noise, 100*rmse/span);
    f = newfig(1600, 900);
    ax = subplot(3,1,1); stairs(d.t, d.(n), 'Color', INK, 'LineWidth', 1.6);
    styl(ax, [n ' (\mug/kg/min)'], [-0.3 2.5]);
    title(ax, sprintf('Input: %s 0 -> %d (t = %d min)', n, du, t0), 'FontName', FONT, 'Color', INK);
    ax = subplot(3,1,[2 3]);
    plot(d.t, yy, 'Color', GRAY, 'LineWidth', 1.1); hold(ax, 'on');
    plot(d.t, ym, 'Color', TEAL, 'LineWidth', 2.4);
    styl(ax, ylab, []);
    title(ax, sprintf('%s: %s → %s   (RMSE = %.2f)', g, n, y, rmse), 'FontName', FONT, 'Color', INK);
    legend(ax, {'Patient (Simulink, with noise)', sprintf('Identified FOPDT  K=%.3f, \\tau=%.3f, \\theta=%.3f', p)}, ...
        'Location', 'best', 'FontName', FONT, 'FontSize', 12, 'Box', 'off');
    xlabel(ax, 'Time (min)'); savefig2(f, figDir, ['fig_' g]);
end
fclose(fid);
type(fullfile(here, 'fit_summary.csv'));

% ---------- helpers ----------
function f = newfig(w, h)
    f = figure('Color', 'w', 'Position', [50 50 w h], 'Visible', 'off');
end
function styl(ax, ylab, yl)
    set(ax, 'FontName', 'Malgun Gothic', 'FontSize', 13, 'Color', 'w', ...
        'XColor', [0.35 0.35 0.35], 'YColor', [0.35 0.35 0.35], 'Box', 'off', ...
        'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1, 'XLim', [0 20]);
    grid(ax, 'on'); ylabel(ax, ylab);
    if ~isempty(yl), ylim(ax, yl); end
end
function savefig2(f, dirp, name)
    exportgraphics(f, fullfile(dirp, [name '.png']), 'Resolution', 150, 'BackgroundColor', 'white');
    close(f);
end
