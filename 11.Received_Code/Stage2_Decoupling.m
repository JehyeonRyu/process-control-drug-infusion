
%% =======================================================
% PROCESS CONTROL FINAL TEAM PROJECT
% Stage 2-5: Decoupling Comparison
%
% Actual cpc_drug Patient Block
%
% 1. No Decoupling
% 2. Static Decoupling
% 3. Dynamic Decoupling
%
% Diagonal and Cross Pairings
% Educational simulation only
%% =======================================================

clear;
clc;
close all;

%% 1. Check Existing Simulink Models

models = {'DrugCL_Diagonal','DrugCL_Cross'};

for p = 1:2
    if ~bdIsLoaded(models{p})
        error(['Model %s is not loaded. ' ...
            'Run Stage2_PatientTest.m first.'], ...
            models{p});
    end
end

%% 2. Identified FOPDT Parameters

% Rows: MAP, CO
% Columns: SNP, DPM

K = [-5.8899  3.1254;
     12.0020  4.9985];

tau = [0.76264 2.4239;
       0.69053 5.1042];

theta = [1.0666 1.8000;
         1.0822 2.1404];

pairings = [1 2;
            2 1];

pairNames = {'Diagonal','Cross'};

modeNames = {'NoDec','Static','Dynamic'};

%% 3. Simulation Conditions

% First move to a feasible common setpoint.
% Then perform one test at a time.

baseTarget = [119;135];

stepTime = 20;
testTime = 100;
stopTime = 160;

dt = 0.1;
tGrid = (0:dt:stopTime)';

% Test 1: additional MAP setpoint step
% Test 2: additional CO setpoint step
% Test 3: disturbance only

testNames = {'MAP_Step','CO_Step','Disturbance'};

extraMAP = [2 0 0];
extraCO  = [0 5 0];
distFlag = [0 0 1];

%% 4. Prepare Result Storage

Runs = cell(2,3,3);

PairCol = strings(0,1);
ModeCol = strings(0,1);
TestCol = strings(0,1);

IAE_MAP = [];
IAE_CO = [];

PeakInteraction = [];

MaxSNP = [];
MaxDPM = [];

SatFraction = [];

%% 5. Build Decoupler Connections

for p = 1:2

    mdl = models{p};
    pair = pairings(p,:);

    fprintf('\n==============================\n');
    fprintf('%s Pairing\n',pairNames{p});
    fprintf('==============================\n');

    % Add decoupler and reference-test blocks
    % to the existing generated model.

    prepareDecouplerModel(mdl,pair);

    % Static decoupler gains

    d12 = -K(1,pair(2))/K(1,pair(1));
    d21 = -K(2,pair(1))/K(2,pair(2));

    % Dynamic decoupler time delays

    delay12 = ...
        theta(1,pair(2))-theta(1,pair(1));

    delay21 = ...
        theta(2,pair(1))-theta(2,pair(2));

    fprintf('Static D12 = %.6f\n',d12);
    fprintf('Static D21 = %.6f\n',d21);

    fprintf('Ideal D12 delay = %.6f\n',delay12);
    fprintf('Ideal D21 delay = %.6f\n',delay21);

    if delay12 < 0 || delay21 < 0
        disp(['Negative ideal delay detected: ' ...
              'time advance will be omitted.']);
    end

    %% 6. Compare Three Decoupling Modes

    for m = 1:3

        fprintf('\nMode: %s\n',modeNames{m});

        % Set decoupler transfer functions

        if m == 1

            % No Decoupling

            n12 = 0; den12 = 1; td12 = 1e-6;
            n21 = 0; den21 = 1; td21 = 1e-6;
        elseif m == 2

            % Static Decoupling

            n12 = d12; den12 = 1; td12 = 1e-6;
            n21 = d21; den21 = 1; td21 = 1e-6;

        else

            % Dynamic Decoupling
            % Causal approximation:
            % remove any negative time advance.

            n12 = d12*[tau(1,pair(1)) 1];
            den12 = [tau(1,pair(2)) 1];
            td12 = max(delay12,1e-6);

            n21 = d21*[tau(2,pair(2)) 1];
            den21 = [tau(2,pair(1)) 1];
            td21 = max(delay21,1e-6);

        end

        %% 7. Run Three Tests

        for c = 1:3

            simIn = Simulink.SimulationInput(mdl);

            % Configure decoupler 12

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC12_TF'], ...
                'Numerator',mat2str(n12,12));

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC12_TF'], ...
                'Denominator',mat2str(den12,12));

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC12_Delay'], ...
                'DelayTime',num2str(td12,12));

            % Configure decoupler 21

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC21_TF'], ...
                'Numerator',mat2str(n21,12));

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC21_TF'], ...
                'Denominator',mat2str(den21,12));

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC21_Delay'], ...
                'DelayTime',num2str(td21,12));

            % Set the original PI parameters

            for i = 1:2

                j = pair(i);

                lambda = 3*max( ...
                    tau(i,j),theta(i,j));

                Kc = tau(i,j)/( ...
                    K(i,j)*(lambda+theta(i,j)));

                Ti = tau(i,j);
                Ki = Kc/Ti;

                simIn = simIn.setBlockParameter( ...
                    sprintf('%s/Kp%d',mdl,i), ...
                    'Gain',num2str(Kc,16));

                simIn = simIn.setBlockParameter( ...
                    sprintf('%s/Ki%d',mdl,i), ...
                    'Gain',num2str(Ki,16));

                % Signed virtual controller signals
                % are allowed. Physical input saturation
                % is applied after the decoupler.
                %
                % The original anti-windup path is not
                % suitable for the modified actuator.
                % This preliminary test disables it.

                simIn = simIn.setBlockParameter( ...
                    sprintf('%s/AWGain%d',mdl,i), ...
                    'Gain','0');

            end

            % Base reference values

            simIn = simIn.setBlockParameter( ...
                [mdl '/Ref1'], ...
                'FinalValue',num2str(baseTarget(1)));

            simIn = simIn.setBlockParameter( ...
                [mdl '/Ref2'], ...
                'FinalValue',num2str(baseTarget(2)));

            % Extra reference steps at t = 100

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC_RefExtra1'], ...
                'FinalValue',num2str(extraMAP(c)));

            simIn = simIn.setBlockParameter( ...
                [mdl '/DC_RefExtra2'], ...
                'FinalValue',num2str(extraCO(c)));

            % Disturbance step

            simIn = simIn.setBlockParameter( ...
                [mdl '/DisturbanceFlag'], ...
                'Time',num2str(testTime));

            simIn = simIn.setBlockParameter( ...
                [mdl '/DisturbanceFlag'], ...
                'FinalValue',num2str(distFlag(c)));

            simIn = simIn.setModelParameter( ...
                'StopTime',num2str(stopTime));

            simIn = simIn.setModelParameter( ...
                'ReturnWorkspaceOutputs','on');

            %% 8. Simulate Actual Patient

            fprintf('  Running %s...\n',testNames{c});

            simOut = sim(simIn);

            MAP = readDCSignal( ...
                simOut,'CL_MAP',tGrid);

            CO = readDCSignal( ...
                simOut,'CL_CO',tGrid);

            dose1 = readDCSignal( ...
                simOut,'DC_Actual1',tGrid);

            dose2 = readDCSignal( ...
                simOut,'DC_Actual2',tGrid);

            % Map paired inputs back to physical drugs

            U = zeros(numel(tGrid),2);

            U(:,pair(1)) = dose1;
            U(:,pair(2)) = dose2;

            SNP = U(:,1);
            DPM = U(:,2);

            Runs{p,m,c} = struct( ...
                't',tGrid, ...
                'MAP',MAP, ...
                'CO',CO, ...
                'SNP',SNP, ...
                'DPM',DPM);

            %% 9. Performance Measures

            mask = tGrid>=testTime;

            tEval = tGrid(mask);

            targetMAP = baseTarget(1)+extraMAP(c);
            targetCO  = baseTarget(2)+extraCO(c);

            errorMAP = targetMAP-MAP(mask);
            errorCO  = targetCO-CO(mask);

            iaeMAP = trapz(tEval,abs(errorMAP));
            iaeCO = trapz(tEval,abs(errorCO));

            % For a single setpoint change,
            % evaluate the output not being changed.

            if c == 1

                other = CO(mask);
                otherBase = baseTarget(2);

            elseif c == 2

                other = MAP(mask);
                otherBase = baseTarget(1);

            else

                other = [];
                otherBase = NaN;

            end

            if isempty(other)

                peak = NaN;

            else

                otherSmooth = smoothdata( ...
                    other,'movmean',11);

                peak = max(abs( ...
                    otherSmooth-otherBase));

            end

            % Check physical actuator limits

            satSNP = (SNP(mask)<=1e-4) | ...
                     (SNP(mask)>=9.9999);

            satDPM = (DPM(mask)<=1e-4) | ...
                     (DPM(mask)>=9.9999);

            satFraction = mean(satSNP | satDPM);

            %% 10. Store Results

            PairCol(end+1,1) = ...
                string(pairNames{p});

            ModeCol(end+1,1) = ...
                string(modeNames{m});

            TestCol(end+1,1) = ...
                string(testNames{c});

            IAE_MAP(end+1,1) = iaeMAP;
            IAE_CO(end+1,1) = iaeCO;

            PeakInteraction(end+1,1) = peak;

            MaxSNP(end+1,1) = max(SNP(mask));
            MaxDPM(end+1,1) = max(DPM(mask));

            SatFraction(end+1,1) = satFraction;

            fprintf('  Completed.\n');

            if satFraction > 0.05

                fprintf(['  WARNING: Actuator at a ' ...
                    'limit for %.1f%% of test period.\n'], ...
                    100*satFraction);

            end

        end
    end
end

%% 11. Final Comparison Table

DecouplingResults = table( ...
    PairCol,ModeCol,TestCol, ...
    IAE_MAP,IAE_CO,PeakInteraction, ...
    MaxSNP,MaxDPM,SatFraction, ...
    'VariableNames',{ ...
    'Pairing','Decoupling','Test', ...
    'IAE_MAP','IAE_CO','PeakInteraction', ...
    'MaxSNP','MaxDPM','SatFraction'});

disp(' ');
disp('========================================');
disp('STAGE 2-5 DECOUPLING RESULTS');
disp('========================================');

disp(DecouplingResults);

%% 12. Plot Results

plotColors = lines(3);

for p = 1:2

    figure('Color','w', ...
        'Name',[pairNames{p} ' Decoupling']);

    for c = 1:3

        for output = 1:2

            subplot(3,2,2*(c-1)+output);

            hold on;

            for m = 1:3

                r = Runs{p,m,c};

                if output == 1
                    y = r.MAP;
                else
                    y = r.CO;
                end

                % Smoothing for display only

                yPlot = smoothdata( ...
                    y,'movmean',11);

                plot(tGrid,yPlot, ...
                    'Color',plotColors(m,:), ...
                    'LineWidth',1.3);

            end

            % Reference trajectory

            if output == 1

                ref = 120*ones(size(tGrid));
                ref(tGrid>=stepTime) = 119;

                if c == 1
                    ref(tGrid>=testTime) = 121;
                end

                ylabel('MAP (mmHg)');

            else

                ref = 130*ones(size(tGrid));
                ref(tGrid>=stepTime) = 135;

                if c == 2
                    ref(tGrid>=testTime) = 140;
                end

                ylabel('CO (mL/kg/min)');

            end

            plot(tGrid,ref,'k--','LineWidth',1.2);

            xline(testTime,'k:');

            title([testNames{c} ...
                ' - Output ' num2str(output)]);

            xlabel('Time');

            grid on;

            if c == 1 && output == 1

                legend('No Decoupling', ...
                       'Static Decoupling', ...
                       'Dynamic Decoupling', ...
                       'Set Point', ...
                       'Location','best');

            end

        end
    end

    sgtitle([pairNames{p} ...
        ' - Decoupling Comparison']);

end

%% 13. Save Results

writetable(DecouplingResults, ...
    'Stage2_DecouplingResults.csv');

save('Stage2_DecouplingResults.mat', ...
    'DecouplingResults','Runs');

disp(' ');
disp('STAGE 2-5 DECOUPLING TEST COMPLETED');


%% =====================================================
% Local Function 1: Add Decoupler to Existing Model
%% =====================================================

function prepareDecouplerModel(mdl,pair)

    % Do not add the same blocks twice

    if getSimulinkBlockHandle( ...
            [mdl '/DC_Sum1']) > 0

        disp('Decoupler connections already exist.');
        return;

    end

    % Disconnect the existing control signals
    % from the physical Patient input ports.

    for i = 1:2

        delete_line(mdl, ...
            sprintf('DoseChoice%d/1',i), ...
            sprintf('Patient/%d',pair(i)));

    end

    %% Add Decoupling Sums

    add_block('simulink/Math Operations/Sum', ...
        [mdl '/DC_Sum1'], ...
        'Inputs','++', ...
        'Position',[980 250 1010 280]);

    add_block('simulink/Math Operations/Sum', ...
        [mdl '/DC_Sum2'], ...
        'Inputs','++', ...
        'Position',[980 390 1010 420]);

    %% Add Dynamic Decouplers

    add_block('simulink/Continuous/Transfer Fcn', ...
        [mdl '/DC12_TF'], ...
        'Numerator','0', ...
        'Denominator','1', ...
        'Position',[920 590 980 620]);

    add_block('simulink/Continuous/Transport Delay', ...
        [mdl '/DC12_Delay'], ...
        'DelayTime','1e-6', ...
        'Position',[1020 590 1080 620]);

    add_block('simulink/Continuous/Transfer Fcn', ...
        [mdl '/DC21_TF'], ...
        'Numerator','0', ...
        'Denominator','1', ...
        'Position',[920 680 980 710]);

    add_block('simulink/Continuous/Transport Delay', ...
        [mdl '/DC21_Delay'], ...
        'DelayTime','1e-6', ...
        'Position',[1020 680 1080 710]);

    %% Physical Input Saturation

    for i = 1:2

        add_block( ...
            'simulink/Discontinuities/Saturation', ...
            sprintf('%s/DC_Sat%d',mdl,i), ...
            'UpperLimit','10', ...
            'LowerLimit','0', ...
            'Position',[1040 250+140*(i-1) ...
                        1080 280+140*(i-1)]);

        add_block( ...
            'simulink/Sinks/To Workspace', ...
            sprintf('%s/DC_Log%d',mdl,i), ...
            'VariableName', ...
            sprintf('DC_Actual%d',i), ...
            'SaveFormat','Timeseries', ...
            'Position',[1160 540+70*i ...
                        1250 570+70*i]);

    end

    %% Connect Virtual PI Control Signals
    %
    % Use signed raw PI outputs, not the
    % individual saturations before decoupling.

    add_line(mdl, ...
        'RawDose1/1','DC_Sum1/1', ...
        'autorouting','on');

    add_line(mdl, ...
        'RawDose2/1','DC12_TF/1', ...
        'autorouting','on');

    add_line(mdl, ...
        'DC12_TF/1','DC12_Delay/1', ...
        'autorouting','on');

    add_line(mdl, ...
        'DC12_Delay/1','DC_Sum1/2', ...
        'autorouting','on');

    add_line(mdl, ...
        'RawDose2/1','DC_Sum2/1', ...
        'autorouting','on');

    add_line(mdl, ...
        'RawDose1/1','DC21_TF/1', ...
        'autorouting','on');

    add_line(mdl, ...
        'DC21_TF/1','DC21_Delay/1', ...
        'autorouting','on');

    add_line(mdl, ...
        'DC21_Delay/1','DC_Sum2/2', ...
        'autorouting','on');

    %% Connect Physical Drug Inputs

    for i = 1:2

        add_line(mdl, ...
            sprintf('DC_Sum%d/1',i), ...
            sprintf('DC_Sat%d/1',i), ...
            'autorouting','on');

        add_line(mdl, ...
            sprintf('DC_Sat%d/1',i), ...
            sprintf('Patient/%d',pair(i)), ...
            'autorouting','on');

        add_line(mdl, ...
            sprintf('DC_Sat%d/1',i), ...
            sprintf('DC_Log%d/1',i), ...
            'autorouting','on');

    end

    %% Add Additional Setpoint Test Steps

    for i = 1:2

        % Disconnect the direct reference connection

        delete_line(mdl, ...
            sprintf('Ref%d/1',i), ...
            sprintf('Error%d/1',i));

        row = 60+(i-1)*400;

        % Additional step at t = 100

        add_block('simulink/Sources/Step', ...
            sprintf('%s/DC_RefExtra%d',mdl,i), ...
            'Time','100', ...
            'InitialValue','0', ...
            'FinalValue','0', ...
            'Position',[30 row+80 80 row+110]);

        add_block('simulink/Math Operations/Sum', ...
            sprintf('%s/DC_RefSum%d',mdl,i), ...
            'Inputs','++', ...
            'Position',[95 row 115 row+40]);

        add_line(mdl, ...
            sprintf('Ref%d/1',i), ...
            sprintf('DC_RefSum%d/1',i), ...
            'autorouting','on');

        add_line(mdl, ...
            sprintf('DC_RefExtra%d/1',i), ...
            sprintf('DC_RefSum%d/2',i), ...
            'autorouting','on');

        add_line(mdl, ...
            sprintf('DC_RefSum%d/1',i), ...
            sprintf('Error%d/1',i), ...
            'autorouting','on');

    end

    fprintf('Decoupler added to %s\n',mdl);

end


%% =====================================================
% Local Function 2: Read Timeseries
%% =====================================================

function y = readDCSignal(simOut,varName,tGrid)

    ts = simOut.get(varName);

    t = double(ts.Time(:));
    values = double(ts.Data(:));

    [t,idx] = unique(t,'stable');
    values = values(idx);

    y = interp1(t,values,tGrid, ...
        'linear','extrap');

end
