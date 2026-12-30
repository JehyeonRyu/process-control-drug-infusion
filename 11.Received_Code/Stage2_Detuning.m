
%% =====================================================
% PROCESS CONTROL FINAL TEAM PROJECT
% Stage 2-4: Detuning Test with Actual Patient
%
% Compare:
% Original, MAP 75%, CO 75%,
% Both 75%, Both 50%
%
% Diagonal and Cross Pairings
% Educational simulation only
%% =====================================================

clear;
clc;
close all;

%% 1. Check Existing Simulink Models

modelNames = {'DrugCL_Diagonal','DrugCL_Cross'};

% The previous Stage2_PatientTest script builds
% these two Simulink models.

if ~bdIsLoaded(modelNames{1}) || ...
   ~bdIsLoaded(modelNames{2})

    fprintf('Rebuilding Patient test models...\n');

    if exist('Stage2_PatientTest.m','file') == 2

        run('Stage2_PatientTest.m');

    else

        error(['Stage2_PatientTest.m not found. ' ...
          'Run the previous Stage 2-3 script first.']);

    end

end

disp('Patient test models are ready.');


%% 2. Identified FOPDT Parameters

% Rows: MAP, CO
% Columns: SNP, DPM

K = [-5.8899, 3.1254;
     12.0020, 4.9985];

tau = [0.76264, 2.4239;
       0.69053, 5.1042];

theta = [1.0666, 1.8000;
         1.0822, 2.1404];


%% 3. Pairing Settings

pairings = [1 2;
            2 1];

pairNames = {'Diagonal','Cross'};

modelNames = {'DrugCL_Diagonal', ...
              'DrugCL_Cross'};


%% 4. Detuning Conditions

% Column 1: MAP loop gain multiplier
% Column 2: CO loop gain multiplier

tuneFactors = [
    1.00, 1.00;
    0.75, 1.00;
    1.00, 0.75;
    0.75, 0.75;
    0.50, 0.50
];

tuneNames = {
    'Original';
    'MAP_75';
    'CO_75';
    'Both_75';
    'Both_50'
};

nTune = size(tuneFactors,1);


%% 5. Simulation Conditions

stepTime = 20;
distTime = 100;
stopTime = 250;

dt = 0.1;

tGrid = (0:dt:stopTime)';

ySS = [120;130];

% Simulation reference values

yTarget = [119;135];

% Create reference trajectories

refMAP = ySS(1)*ones(size(tGrid));
refCO  = ySS(2)*ones(size(tGrid));

refMAP(tGrid>=stepTime) = yTarget(1);
refCO(tGrid>=stepTime)  = yTarget(2);


%% 6. Initialize Result Storage

% Third dimension:
% 1 = no disturbance
% 2 = with disturbance

Runs = cell(2,nTune,2);

PairCol = strings(0,1);
TuneCol = strings(0,1);

SP_IAE_MAP = [];
SP_IAE_CO = [];

DIST_IAE_MAP = [];
DIST_IAE_CO = [];

DIST_Peak_MAP = [];
DIST_Peak_CO = [];

FinalError_MAP = [];
FinalError_CO = [];

MaxSNP = [];
MaxDPM = [];


%% 7. Run Detuning Experiments

for p = 1:2

    mdl = modelNames{p};

    pair = pairings(p,:);

    fprintf('\n====================================\n');
    fprintf('%s Pairing\n',pairNames{p});
    fprintf('====================================\n');

    for q = 1:nTune

        fprintf('\nTuning: %s\n',tuneNames{q});

        factors = tuneFactors(q,:);

        %% 7.1 Calculate PI Controller Gains

        Kc = zeros(2,1);
        Ki = zeros(2,1);
        Ti = zeros(2,1);

        for i = 1:2

            j = pair(i);

            lambda = 3*max( ...
                tau(i,j),theta(i,j));

            Kc0 = tau(i,j)/ ...
                (K(i,j)*(lambda+theta(i,j)));

            Ti(i) = tau(i,j);

            Kc(i) = factors(i)*Kc0;

            Ki(i) = Kc(i)/Ti(i);

            fprintf( ...
                'Loop %d: Kc=%.6f, Ti=%.6f\n', ...
                i,Kc(i),Ti(i));

        end

        %% 7.2 Simulate Without and With Disturbance

        for test = 1:2

            simIn = Simulink.SimulationInput(mdl);

            % Change proportional and integral gains

            for i = 1:2

                kpBlock = sprintf('%s/Kp%d',mdl,i);
                kiBlock = sprintf('%s/Ki%d',mdl,i);

                simIn = simIn.setBlockParameter( ...
                    kpBlock,'Gain',num2str(Kc(i),16));

                simIn = simIn.setBlockParameter( ...
                    kiBlock,'Gain',num2str(Ki(i),16));

                % Enable closed-loop control

                enableBlock = sprintf( ...
                    '%s/EnableCL%d',mdl,i);

                simIn = simIn.setBlockParameter( ...
                    enableBlock,'Value','1');

            end

            % Disturbance condition

            if test == 1

                distValue = 0;

            else

                distValue = 1;

            end

            simIn = simIn.setBlockParameter( ...
                [mdl '/DisturbanceFlag'], ...
                'FinalValue',num2str(distValue));

            simIn = simIn.setModelParameter( ...
                'StopTime',num2str(stopTime));

            simIn = simIn.setModelParameter( ...
                'ReturnWorkspaceOutputs','on');

            % Run the actual Patient model

            simOut = sim(simIn);

            % Read signals

            MAP = readDrugSignal( ...
                simOut,'CL_MAP',tGrid);

            CO = readDrugSignal( ...
                simOut,'CL_CO',tGrid);

            SNP = readDrugSignal( ...
                simOut,'CL_SNP',tGrid);

            DPM = readDrugSignal( ...
                simOut,'CL_DPM',tGrid);

            Runs{p,q,test} = struct( ...
                't',tGrid, ...
                'MAP',MAP, ...
                'CO',CO, ...
                'SNP',SNP, ...
                'DPM',DPM);

            fprintf('  Simulation %d completed.\n',test);

        end

        %% 7.3 Calculate Performance

        noDist = Runs{p,q,1};
        withDist = Runs{p,q,2};

        % Set-point tracking:
        % t=20 to t<100, no disturbance

        maskSP = (tGrid>=stepTime) & ...
                 (tGrid<distTime);

        tSP = tGrid(maskSP);

        eMAP_SP = yTarget(1)-noDist.MAP(maskSP);

        eCO_SP = yTarget(2)-noDist.CO(maskSP);

        iaeMAP_SP = trapz(tSP,abs(eMAP_SP));

        iaeCO_SP = trapz(tSP,abs(eCO_SP));

        % Disturbance rejection:
        % t>=100

        maskDIST = tGrid>=distTime;

        tDIST = tGrid(maskDIST);

        eMAP_DIST = ...
            yTarget(1)-withDist.MAP(maskDIST);

        eCO_DIST = ...
            yTarget(2)-withDist.CO(maskDIST);

        iaeMAP_DIST = ...
            trapz(tDIST,abs(eMAP_DIST));

        iaeCO_DIST = ...
            trapz(tDIST,abs(eCO_DIST));

        peakMAP = max(abs(eMAP_DIST));

        peakCO = max(abs(eCO_DIST));

        % Average final error over last 10 time units

        tailMask = tGrid >= (stopTime-10);

        finalMAP = yTarget(1)- ...
            mean(withDist.MAP(tailMask));

        finalCO = yTarget(2)- ...
            mean(withDist.CO(tailMask));

        % Maximum drug inputs

        maxSNP = max(withDist.SNP);

        maxDPM = max(withDist.DPM);

        %% 7.4 Store Results

        PairCol(end+1,1) = string(pairNames{p});

        TuneCol(end+1,1) = string(tuneNames{q});

        SP_IAE_MAP(end+1,1) = iaeMAP_SP;
        SP_IAE_CO(end+1,1) = iaeCO_SP;

        DIST_IAE_MAP(end+1,1) = iaeMAP_DIST;
        DIST_IAE_CO(end+1,1) = iaeCO_DIST;

        DIST_Peak_MAP(end+1,1) = peakMAP;
        DIST_Peak_CO(end+1,1) = peakCO;

        FinalError_MAP(end+1,1) = finalMAP;
        FinalError_CO(end+1,1) = finalCO;

        MaxSNP(end+1,1) = maxSNP;
        MaxDPM(end+1,1) = maxDPM;

    end

end


%% 8. Performance Summary

DetuningResults = table( ...
    PairCol,TuneCol, ...
    SP_IAE_MAP,SP_IAE_CO, ...
    DIST_IAE_MAP,DIST_IAE_CO, ...
    DIST_Peak_MAP,DIST_Peak_CO, ...
    FinalError_MAP,FinalError_CO, ...
    MaxSNP,MaxDPM, ...
    'VariableNames',{ ...
    'Pairing','Tuning', ...
    'SP_IAE_MAP','SP_IAE_CO', ...
    'DIST_IAE_MAP','DIST_IAE_CO', ...
    'DIST_Peak_MAP','DIST_Peak_CO', ...
    'FinalError_MAP','FinalError_CO', ...
    'MaxSNP','MaxDPM'});

disp(' ');
disp('========================================');
disp('STAGE 2-4 DETUNING RESULTS');
disp('========================================');

disp(DetuningResults);


%% 9. Plot Results

plotColors = lines(nTune);

for p = 1:2

    fig = figure('Color','w', ...
        'Name',[pairNames{p} ' Detuning']);

    % MAP Response

    subplot(2,2,1);

    for q = 1:nTune

        r = Runs{p,q,2};

        plot(tGrid, ...
            smoothdata(r.MAP,'movmean',11), ...
            'Color',plotColors(q,:), ...
            'LineWidth',1.3);

        hold on;

    end

    plot(tGrid,refMAP,'k--','LineWidth',1.5);

    xline(distTime,'k:');

    xlabel('Time');
    ylabel('MAP (mmHg)');
    title('MAP - Disturbance Test');

    grid on;

    legend([tuneNames;{'Set Point'}], ...
        'Location','best');

    % CO Response

    subplot(2,2,2);

    for q = 1:nTune

        r = Runs{p,q,2};

        plot(tGrid, ...
            smoothdata(r.CO,'movmean',11), ...
            'Color',plotColors(q,:), ...
            'LineWidth',1.3);

        hold on;

    end

    plot(tGrid,refCO,'k--','LineWidth',1.5);

    xline(distTime,'k:');

    xlabel('Time');
    ylabel('CO (mL/kg/min)');
    title('CO - Disturbance Test');

    grid on;

    % SNP Input

    subplot(2,2,3);

    for q = 1:nTune

        r = Runs{p,q,2};

        plot(tGrid, ...
            smoothdata(r.SNP,'movmean',11), ...
            'Color',plotColors(q,:), ...
            'LineWidth',1.3);

        hold on;

    end

    xline(distTime,'k:');

    xlabel('Time');
    ylabel('SNP (ug/kg/min)');
    title('SNP Infusion');

    grid on;

    % DPM Input

    subplot(2,2,4);

    for q = 1:nTune

        r = Runs{p,q,2};

        plot(tGrid, ...
            smoothdata(r.DPM,'movmean',11), ...
            'Color',plotColors(q,:), ...
            'LineWidth',1.3);

        hold on;

    end

    xline(distTime,'k:');

    xlabel('Time');
    ylabel('DPM (ug/kg/min)');
    title('DPM Infusion');

    grid on;

    sgtitle([pairNames{p} ...
        ' - Actual Patient Detuning Comparison']);

    % Save comparison figure

    saveas(fig, ...
        ['Stage2_Detuning_' pairNames{p} '.png']);

end


%% 10. Save Results

writetable(DetuningResults, ...
    'Stage2_DetuningResults.csv');

save('Stage2_DetuningResults.mat', ...
    'DetuningResults','Runs','tuneFactors');

disp(' ');
disp('STAGE 2-4 DETUNING TEST COMPLETED');


%% =====================================================
% Local Function: Read Timeseries
%% =====================================================

function y = readDrugSignal(simOut,varName,tGrid)

    ts = simOut.get(varName);

    t = double(ts.Time(:));
    values = double(ts.Data(:));

    [t,idx] = unique(t,'stable');

    values = values(idx);

    y = interp1(t,values,tGrid, ...
        'linear','extrap');

end
