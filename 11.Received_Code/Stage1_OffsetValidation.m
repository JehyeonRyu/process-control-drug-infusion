function OffsetValidation = Stage1_OffsetValidation()
% Fixed-offset comparison against the EXISTING reported FOPDT model.
% Only two Patient simulations: SNP=0.7 alone, then DPM=0.7 alone.
% Model noise is untouched; no noise parameter checks or overrides.
% DPM -> MAP only: add the fixed prior mean residual +0.040899 mmHg.
% Original and offset predictions use the SAME measured response.
% Offset came from prior data at the same conditions: this is a repeat-condition
% comparison, NOT independent validation of the learned offset.
% Run from the Command Window, with cpc_drug already available:
%   OffsetValidation = Stage1_OffsetValidation;
%
% This is a function: it does not clear the base workspace or close figures.
% K, tau, theta are the exact existing constants in the supplied Stage2 code.
% They are NOT replaced by the latest Kfit/tauFit/thetaFit and are NOT refit.
% Patient measurements come ONLY from sim(simIn), never from a surrogate.

%% 1. Freeze the model and declare the validation protocol before simulation
cfg.Model = 'cpc_drug';
cfg.K = [-5.8899, 3.1254; 12.0020, 4.9985];
cfg.Tau = [0.76264, 2.4239; 0.69053, 5.1042];
cfg.Theta = [1.0666, 1.8000; 1.0822, 2.1404];
cfg.InitialOutput = 'median(y(tGrid < stepTime - 0.2)), as in Stage1';
cfg.ParameterSource = 'Existing constants in the supplied Stage2 scripts';
cfg.Refit = false;
cfg.Offset = [0, 0.040899; 0, 0]; % Rows MAP/CO; columns SNP/DPM
cfg.OffsetSource = ['User-supplied prior run_20261206_184327; ' ...
    'DPM-to-MAP full-window mean error (rounded)'];
cfg.ComparisonType = ['Fixed-offset repeat-condition comparison; ' ...
    'not independent validation of the learned offset'];
cfg.OffsetApplication = 'Add constant to predictions over the full 0-40 min';
cfg.StepTime = 5;
cfg.StopTime = 40;
cfg.GridStep = 0.05;
cfg.Amplitude = [0.7, 0.7];
cfg.NoisePolicy = 'Use current model noise unchanged';
cfg.InputNames = {'SNP', 'DPM'};
cfg.OutputNames = {'MAP', 'CO'};
cfg.OutputUnits = {'mmHg', 'mL/kg/min'};
cfg.EvaluationWindow = [0, 40];
cfg.Interpolation = 'linear'; % same grid/interpolation as supplied Stage1
cfg.DuplicateTimes = 'First occurrence, unique(tRaw, stable)';
cfg.ErrorDefinition = 'Measured minus predicted';
cfg.MatlabVersion = version;
cfg.Products = ver;
cfg.Created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

% Preserve the user's MATLAB random stream (mask initialization uses rand).
priorRng = rng;
rngGuard = onCleanup(@() rng(priorRng)); %#ok<NASGU>

%% 2. Preserve the current Stage1 numbers without changing the base workspace
names = {'Kfit', 'tauFit', 'thetaFit', 'Results', 'RGA', 'RMSE', 'FitPct'};
Stage1Snapshot = struct();
for k = 1:numel(names)
    name = names{k};
    if evalin('base', sprintf('exist(''%s'',''var'')', name))
        Stage1Snapshot.(name) = evalin('base', name);
    end
end

outRoot = fullfile(pwd, 'Stage1_Offset_Results');
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
outDir = fullfile(outRoot, ['run_' stamp]);
suffix = 1;
while isfolder(outDir)
    outDir = fullfile(outRoot, sprintf('run_%s_%02d', stamp, suffix));
    suffix = suffix + 1;
end
mkdir(outDir);
fprintf('OffsetValidation output folder:\n%s\n', outDir);
save(fullfile(outDir, 'Stage1_BeforeOffset.mat'), 'Stage1Snapshot');
writeStatus(outDir, 'STARTED: no validation trial has completed yet.');
copyfile([mfilename('fullpath') '.m'], ...
    fullfile(outDir, 'Stage1_OffsetValidation.m'));

%% 3. Inspect the original model; do not modify or save the model file
mdl = cfg.Model;
if ~bdIsLoaded(mdl)
    load_system(mdl);
end
assert(strcmp(get_param(mdl, 'SimulationStatus'), 'stopped'), ...
    'Stop any running simulation before starting validation.');
patient = [mdl '/Patient'];
ph = get_param(patient, 'PortHandles');
assert(numel(ph.Inport) == 3, 'Expected three Patient input ports.');
src = cell(1, 3);
for k = 1:3
    lineHandle = get_param(ph.Inport(k), 'Line');
    assert(lineHandle ~= -1, 'A Patient input is not connected.');
    src{k} = getfullname(get_param(lineHandle, 'SrcBlockHandle'));
end
assert(strcmp(get_param(src{1}, 'BlockType'), 'Step') && ...
       strcmp(get_param(src{2}, 'BlockType'), 'Step'), ...
    'Patient SNP and DPM inputs must be driven by the original Step blocks.');
assert(strcmp(get_param(src{3}, 'BlockType'), 'Constant'), ...
    'The original disturbance input must be a Constant block.');

wks = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'ToWorkspace');
loggedNames = cellfun(@(b) get_param(b, 'VariableName'), wks, ...
    'UniformOutput', false);
assert(any(strcmp(loggedNames, 'MAP')) && any(strcmp(loggedNames, 'CO')), ...
    'Expected To Workspace outputs named MAP and CO.');

cfg.ModelFile = get_param(mdl, 'FileName');
cfg.OriginalSettings = captureSettings(mdl, src, wks);
if ~isempty(cfg.ModelFile) && isfile(cfg.ModelFile)
    mkdir(fullfile(outDir, 'source_model'));
    [~, modelName, modelExt] = fileparts(cfg.ModelFile);
    copyfile(cfg.ModelFile, fullfile(outDir, 'source_model', ...
        [modelName modelExt]));
end

Plan = table((1:2)', cfg.InputNames', ...
    [cfg.Amplitude(1); 0], [0; cfg.Amplitude(2)], ...
    [cfg.StepTime; cfg.StepTime], [cfg.StopTime; cfg.StopTime], [0; 0], ...
    {cfg.NoisePolicy; cfg.NoisePolicy}, ...
    cfg.Offset(1,:)', cfg.Offset(2,:)', ...
    'VariableNames', {'Trial', 'ActiveInput', 'SNP_Final', 'DPM_Final', ...
    'StepTime_min', 'StopTime_min', 'DisturbanceFlag', 'NoisePolicy', ...
    'MAP_OffsetAdded', 'CO_OffsetAdded'});
order = [1, 1; 1, 2; 2, 1; 2, 2];
FixedParameters = table({'G11'; 'G12'; 'G21'; 'G22'}, ...
    [cfg.K(1,1); cfg.K(1,2); cfg.K(2,1); cfg.K(2,2)], ...
    [cfg.Tau(1,1); cfg.Tau(1,2); cfg.Tau(2,1); cfg.Tau(2,2)], ...
    [cfg.Theta(1,1); cfg.Theta(1,2); cfg.Theta(2,1); cfg.Theta(2,2)], ...
    'VariableNames', {'Path', 'K', 'Tau_min', 'Theta_min'});
writetable(Plan, fullfile(outDir, 'Offset_Plan.csv'));
writetable(FixedParameters, fullfile(outDir, 'Fixed_Parameters.csv'));
save(fullfile(outDir, 'Offset_Settings.mat'), ...
    'cfg', 'Plan', 'FixedParameters', 'Stage1Snapshot');
disp('FIXED existing model parameters (no fitting will be performed):');
disp(FixedParameters);
disp('FIXED OFFSET REPEAT-CONDITION COMPARISON:');
disp(cfg.ComparisonType);
disp(cfg.OffsetSource);
disp(Plan);

%% 4. Run exactly two new Patient simulations and compare fixed predictions
t = (0:cfg.GridStep:cfg.StopTime)';
beforeStep = t < cfg.StepTime - 0.2; % Exactly the supplied Stage1 rule
Trials = cell(2, 1);
scores = zeros(2, 2, 4); % Original: output, input, [Fit, RMSE, Mean, MaxAbs]
scoresOffset = zeros(2, 2, 4);
for j = 1:2
    fprintf('\nRunning offset comparison %d/2: %s only...\n', ...
        j, cfg.InputNames{j});
    simIn = Simulink.SimulationInput(mdl);
    for drug = 1:2
        amp = cfg.Amplitude(drug) * double(drug == j);
        simIn = simIn.setBlockParameter(src{drug}, 'Time', ...
            num2str(cfg.StepTime, 17));
        simIn = simIn.setBlockParameter(src{drug}, 'InitialValue', '0');
        simIn = simIn.setBlockParameter(src{drug}, 'FinalValue', ...
            num2str(amp, 17));
    end
    simIn = simIn.setBlockParameter(src{3}, 'Value', '0');
    for k = 1:numel(wks)
        simIn = simIn.setBlockParameter(wks{k}, 'SaveFormat', 'Timeseries');
    end
    % Same simulation overrides as Stage1; retain solver and logging limits.
    simIn = simIn.setModelParameter( ...
        'StopTime', num2str(cfg.StopTime, 17), ...
        'ReturnWorkspaceOutputs', 'on');

    % Only this call produces the measured Patient responses.
    simOut = sim(simIn);
    trialName = cfg.InputNames{j};
    save(fullfile(outDir, ['Offset_' trialName '_Raw.mat']), ...
        'simIn', 'simOut', 'cfg', '-v7.3');
    assert(isequaln(cfg.OriginalSettings, ...
        captureSettings(mdl, src, wks)), ...
        'A temporary setting was not restored; stop and inspect the model.');

    trial = struct();
    trial.Time = t;
    trial.InputCommand = zeros(numel(t), 2);
    trial.InputCommand(t >= cfg.StepTime, j) = cfg.Amplitude(j);
    trial.Measured = zeros(numel(t), 2);
    trial.PredictedOriginal = zeros(numel(t), 2);
    trial.PredictedOffset = zeros(numel(t), 2);
    trial.OffsetAdded = cfg.Offset(:,j);
    trial.InitialOutput = zeros(1, 2);
    for i = 1:2
        ts = simOut.get(cfg.OutputNames{i});
        assert(isa(ts, 'timeseries'), 'Expected a timeseries output.');
        tRaw = double(ts.Time(:));
        yRaw = double(ts.Data(:));
        assert(numel(tRaw) == numel(yRaw) && numel(tRaw) >= 2 && ...
            all(isfinite(tRaw)) && all(isfinite(yRaw)) && ...
            all(diff(tRaw) >= 0), 'Invalid measured output time series.');
        Raw = table(tRaw, yRaw, 'VariableNames', {'Time_min', 'Measured'});
        writetable(Raw, fullfile(outDir, sprintf('Offset_%s_%s_Raw.csv', ...
            trialName, cfg.OutputNames{i})));

        % Same as Stage1: keep the FIRST sample at each duplicate time.
        % Raw CSV above retains every logged sample, including duplicates.
        [tu, ix] = unique(tRaw, 'stable');
        assert(tu(1) <= t(1) && tu(end) >= t(end), ...
            'Logged data do not cover the complete validation interval.');
        y = interp1(tu, yRaw(ix), t, cfg.Interpolation);
        assert(all(isfinite(y)), 'Interpolation produced nonfinite values.');

        % Stage1 initial-output rule uses PRE-STEP measurements only.
        % K, tau and theta remain fixed; there is no model refitting.
        y0 = median(y(beforeStep));
        x = max(0, t - cfg.StepTime - cfg.Theta(i,j));
        shape = 1 - exp(-x / cfg.Tau(i,j));
        shape(t < cfg.StepTime + cfg.Theta(i,j)) = 0;
        yhat = y0 + cfg.K(i,j) * cfg.Amplitude(j) * shape;
        % Do not estimate an offset from this trial. Use prior fixed value.
        yhatOffset = yhat + cfg.Offset(i,j);
        e = y - yhat;
        eOffset = y - yhatOffset;
        use = t >= cfg.EvaluationWindow(1) & t <= cfg.EvaluationWindow(2);
        denom = max(norm(y(use) - mean(y(use))), eps);
        fitPct = 100 * (1 - norm(e(use)) / denom);
        fitPctOffset = 100 * (1 - norm(eOffset(use)) / denom);
        scores(i,j,:) = reshape([fitPct, sqrt(mean(e(use).^2)), ...
            mean(e(use)), max(abs(e(use)))], 1, 1, 4);
        scoresOffset(i,j,:) = reshape([fitPctOffset, ...
            sqrt(mean(eOffset(use).^2)), mean(eOffset(use)), ...
            max(abs(eOffset(use)))], 1, 1, 4);
        trial.Measured(:,i) = y;
        trial.PredictedOriginal(:,i) = yhat;
        trial.PredictedOffset(:,i) = yhatOffset;
        trial.InitialOutput(i) = y0;
        trial.Raw.(cfg.OutputNames{i}) = Raw;
    end
    trial.ErrorOriginal = trial.Measured - trial.PredictedOriginal;
    trial.ErrorOffset = trial.Measured - trial.PredictedOffset;
    Data = table(t, trial.InputCommand(:,1), trial.InputCommand(:,2), ...
        zeros(size(t)), trial.Measured(:,1), trial.PredictedOriginal(:,1), ...
        trial.PredictedOffset(:,1), trial.ErrorOriginal(:,1), ...
        trial.ErrorOffset(:,1), repmat(cfg.Offset(1,j), numel(t), 1), ...
        trial.Measured(:,2), trial.PredictedOriginal(:,2), ...
        trial.PredictedOffset(:,2), trial.ErrorOriginal(:,2), ...
        trial.ErrorOffset(:,2), repmat(cfg.Offset(2,j), numel(t), 1), ...
        'VariableNames', {'Time_min', 'SNP_command', 'DPM_command', ...
        'Disturbance_flag', 'MAP_measured', 'MAP_predicted_original', ...
        'MAP_predicted_offset', 'MAP_error_original', 'MAP_error_offset', ...
        'MAP_offset_added', 'CO_measured', 'CO_predicted_original', ...
        'CO_predicted_offset', 'CO_error_original', 'CO_error_offset', ...
        'CO_offset_added'});
    % Input columns are exact prescribed Step commands, not sensor data.
    writetable(Data, fullfile(outDir, ['Offset_' trialName '_Grid.csv']));
    Trials{j} = trial;

    fig = figure('Color', 'w', 'Name', ['Fixed offset comparison: ' trialName], ...
        'Position', [100, 50, 1050, 850]);
    subplot(3,1,1);
    stairs(t, trial.InputCommand(:,1), 'b-', 'LineWidth', 1.5);
    hold on;
    stairs(t, trial.InputCommand(:,2), 'm--', 'LineWidth', 1.5);
    ylabel('Input (ug/kg/min)');
    xlabel('Time (min)');
    title(sprintf('%s only: 0 to %.1f at t = %.1f min; disturbance = 0', ...
        trialName, cfg.Amplitude(j), cfg.StepTime));
    legend('SNP command', 'DPM command', 'Location', 'best');
    ylim([-0.05, 1.1 * max(cfg.Amplitude)]);
    grid on;
    for i = 1:2
        subplot(3,1,i+1);
        plot(t, trial.Measured(:,i), 'Color', [0.65, 0.65, 0.65]);
        hold on;
        plot(t, trial.PredictedOriginal(:,i), 'r-', 'LineWidth', 1.8);
        plot(t, trial.PredictedOffset(:,i), 'b--', 'LineWidth', 1.8);
        xline(cfg.StepTime, 'k:', 'HandleVisibility', 'off');
        xlabel('Time (min)');
        ylabel(sprintf('%s (%s)', cfg.OutputNames{i}, cfg.OutputUnits{i}));
        title(sprintf(['%s to %s | b = %+.6f | Fit %.2f%% -> %.2f%% | ' ...
            'RMSE %.4f -> %.4f'], trialName, cfg.OutputNames{i}, ...
            cfg.Offset(i,j), scores(i,j,1), scoresOffset(i,j,1), ...
            scores(i,j,2), scoresOffset(i,j,2)));
        legend('Patient measurement', 'Original fixed prediction', ...
            'Prediction + fixed offset', 'Location', 'best');
        grid on;
    end
    sgtitle('Fixed offset comparison: same measured data, unchanged model noise');
    exportgraphics(fig, fullfile(outDir, ['Offset_' trialName '.png']), ...
        'Resolution', 180);
    savefig(fig, fullfile(outDir, ['Offset_' trialName '.fig']));
    writeStatus(outDir, sprintf('PARTIAL: %d/2 trials recorded.', j));
end

%% 5. Save original and offset metrics side by side for all four paths
original = zeros(4, 4);
corrected = zeros(4, 4);
initialValues = zeros(4, 1);
offsetValues = zeros(4, 1);
for k = 1:4
    i = order(k,1);
    j = order(k,2);
    original(k,:) = reshape(scores(i,j,:), 1, 4);
    corrected(k,:) = reshape(scoresOffset(i,j,:), 1, 4);
    initialValues(k) = Trials{j}.InitialOutput(i);
    offsetValues(k) = cfg.Offset(i,j);
end
Summary = [FixedParameters, table(initialValues, offsetValues, ...
    original(:,1), corrected(:,1), original(:,2), corrected(:,2), ...
    original(:,3), corrected(:,3), original(:,4), corrected(:,4), ...
    corrected(:,1)-original(:,1), corrected(:,2)-original(:,2), ...
    'VariableNames', {'InitialOutput', 'OffsetAdded', ...
    'FitOriginalPct', 'FitOffsetPct', 'RMSEOriginal', 'RMSEOffset', ...
    'MeanErrorOriginal', 'MeanErrorOffset', 'MaxAbsErrorOriginal', ...
    'MaxAbsErrorOffset', 'DeltaFit_pp', 'DeltaRMSE'})];
OffsetValidation.Config = cfg;
OffsetValidation.Plan = Plan;
OffsetValidation.FixedParameters = FixedParameters;
OffsetValidation.Results = Summary;
OffsetValidation.Trials = Trials;
OffsetValidation.Stage1Snapshot = Stage1Snapshot;
OffsetValidation.OutputDir = outDir;
OffsetValidation.Complete = true;
writetable(Summary, fullfile(outDir, 'Offset_Comparison.csv'));
save(fullfile(outDir, 'Offset_All.mat'), 'OffsetValidation', '-v7.3');
writeStatus(outDir, 'COMPLETED: both trials and all original/offset scores saved.');
disp('===== FIXED OFFSET COMPARISON: ORIGINAL AND CORRECTED =====');
disp(Summary(:, {'Path', 'OffsetAdded', 'FitOriginalPct', 'FitOffsetPct', ...
    'RMSEOriginal', 'RMSEOffset', 'MeanErrorOriginal', 'MeanErrorOffset', ...
    'DeltaFit_pp'}));
fprintf('All results saved to:\n%s\n', outDir);
fprintf('Offset source: %s\n', cfg.OffsetSource);
fprintf('This repeats prior conditions; it is not independent offset validation.\n');
fprintf('No current-trial offset estimation or K/tau/theta fitting was performed.\n');
end

function settings = captureSettings(mdl, src, wks)
% Record parameters overridden for the trials, plus the original solver.
settings = cell(0,3);
blocks = [{mdl}, src, wks(:)'];
paramLists = {{'StartTime', 'StopTime', 'ReturnWorkspaceOutputs', ...
    'LoadInitialState', 'SaveFinalState', 'FastRestart', 'SimulationMode', ...
    'Solver', 'MaxStep', 'RelTol', 'AbsTol'}, ...
    {'Time', 'InitialValue', 'FinalValue'}, ...
    {'Time', 'InitialValue', 'FinalValue'}, {'Value'}};
for k = 1:numel(wks)
    paramLists{end+1} = {'VariableName', 'SaveFormat', ...
        'MaxDataPoints', 'Decimation'}; %#ok<AGROW>
end
for k = 1:numel(blocks)
    for p = 1:numel(paramLists{k})
        param = paramLists{k}{p};
        settings(end+1,:) = {blocks{k}, param, ...
            get_param(blocks{k}, param)}; %#ok<AGROW>
    end
end
end

function writeStatus(outDir, message)
fid = fopen(fullfile(outDir, 'RUN_STATUS.txt'), 'w');
assert(fid ~= -1, 'Cannot write the validation status file.');
closer = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid, '%s\n', message);
end
