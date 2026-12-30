
%% =====================================================
% PROCESS CONTROL FINAL PROJECT
% Stage 2: SISO vs MV-SISO PI Control
%
% Based on Stage 1 identified FOPDT models
% Educational simulation only
% =====================================================

clear;
clc;
close all;

%% 1. Identified FOPDT Parameters

% Rows: MAP, CO
% Columns: SNP, DPM

K = [-5.8899, 3.1254;
     12.0020, 4.9985];

tau = [0.76264, 2.4239;
       0.69053, 5.1042];

theta = [1.0666, 1.8000;
         1.0822, 2.1404];

%% 2. RGA Analysis

RGA = K .* (inv(K).');

disp('===== RGA MATRIX =====');
disp(RGA);

%% 3. Pairing Candidates

% Diagonal: MAP-SNP, CO-DPM
% Cross   : MAP-DPM, CO-SNP

pairings = {[1 2], [2 1]};
pairNames = {'Diagonal', 'Cross'};

%% 4. Simulation Settings

dt = 0.05;
tEnd = 160;
stepTime = 20;

% Nonzero equilibrium infusion for simulation
% Actual input limits: 0 to 10

u0 = [1; 1];

% Original outputs without drug infusion

ySS = [120; 130];

% Equilibrium output at u0

yEq = ySS + K*u0;

fprintf('\nInitial equilibrium outputs:\n');
fprintf('MAP = %.4f\n', yEq(1));
fprintf('CO  = %.4f\n', yEq(2));

%% 5. Set-point Test Cases

% Test 1: MAP reference +1
% Test 2: CO reference +2
%
% Changes relative to yEq (simulation only)

refChanges = [1 0;
              0 2];

testNames = {'MAP_Setpoint', ...
             'CO_Setpoint'};

%% 6. Controller Comparison

% 1: Independent SISO
% 2: Coupled MV-SISO
% 3: Detuned MV-SISO

controlNames = {'Independent_SISO', ...
                'MV_SISO', ...
                'Detuned_MV_SISO'};

% Results containers

CaseCol = {};
PairCol = {};
ControlCol = {};

IAE_MAP = [];
IAE_CO = [];

PeakOther = [];

FinalError_MAP = [];
FinalError_CO = [];

%% 7. Run All Comparisons

for p = 1:2

    pair = pairings{p};

    for test = 1:2

        refStep = refChanges(test,:)';

        runs = cell(1,3);

        for m = 1:3

            if m == 1

                modelType = 'isolated';
                gainFactor = 1.0;

            elseif m == 2

                modelType = 'coupled';
                gainFactor = 1.0;

            else

                modelType = 'coupled';
                gainFactor = 0.5;

            end

            out = runMVControl( ...
                K,tau,theta,pair, ...
                modelType,gainFactor, ...
                refStep,u0,ySS, ...
                dt,tEnd,stepTime);

            runs{m} = out;

            % Performance measures

            CaseCol{end+1,1} = testNames{test};

            PairCol{end+1,1} = pairNames{p};

            ControlCol{end+1,1} = controlNames{m};

            IAE_MAP(end+1,1) = out.IAE(1);

            IAE_CO(end+1,1) = out.IAE(2);

            % Output that did not receive a set-point step

            if test == 1
                other = 2;
            else
                other = 1;
            end

            mask = out.t >= stepTime;

            PeakOther(end+1,1) = max(abs( ...
                out.y(mask,other)-yEq(other)));

            FinalError_MAP(end+1,1) = ...
                out.r(end,1)-out.y(end,1);

            FinalError_CO(end+1,1) = ...
                out.r(end,2)-out.y(end,2);

        end

        %% 8. Plot Set-point Responses

        figure('Color','w', ...
            'Name',[pairNames{p} '_' testNames{test}]);

        for output = 1:2

            subplot(2,1,output);

            plot(runs{1}.t, ...
                 runs{1}.r(:,output), ...
                 'k--','LineWidth',1.5);

            hold on;

            plot(runs{1}.t, ...
                 runs{1}.y(:,output), ...
                 'g','LineWidth',1.5);

            plot(runs{2}.t, ...
                 runs{2}.y(:,output), ...
                 'r','LineWidth',1.5);

            plot(runs{3}.t, ...
                 runs{3}.y(:,output), ...
                 'b','LineWidth',1.5);

            xline(stepTime,'k:');

            xlabel('Simulation Time');

            if output == 1

                ylabel('MAP (mmHg)');

            else

                ylabel('CO (mL/kg/min)');

            end

            title(sprintf('%s - %s', ...
                pairNames{p}, ...
                testNames{test}), 'Interpreter','none');

            legend('Set Point', ...
                   'Independent SISO', ...
                   'MV-SISO', ...
                   'Detuned MV-SISO', ...
                   'Step Time', ...
                   'Location','best');

            grid on;

        end

    end

end

%% 9. Display Performance Results

Summary = table( ...
    CaseCol,PairCol,ControlCol, ...
    IAE_MAP,IAE_CO,PeakOther, ...
    FinalError_MAP,FinalError_CO, ...
    'VariableNames', ...
    {'Test','Pairing','Controller', ...
     'IAE_MAP','IAE_CO','PeakInteraction', ...
     'FinalError_MAP','FinalError_CO'});

disp(' ');
disp('===== STAGE 2 PERFORMANCE RESULTS =====');
disp(Summary);

%% 10. Display PI Tuning Parameters

for p = 1:2

    pair = pairings{p};

    fprintf('\n===== %s PAIRING =====\n', ...
        pairNames{p});

    for i = 1:2

        j = pair(i);

        lambda = 3*max(tau(i,j),theta(i,j));

        Kc = tau(i,j)/( ...
            K(i,j)*(lambda+theta(i,j)));

        Ti = tau(i,j);

        fprintf('Output %d - Input %d\n',i,j);

        fprintf('Kc = %.6f\n',Kc);

        fprintf('Ti = %.6f\n',Ti);

    end

end

%% 11. Save Performance Table

writetable(Summary,'Stage2_Performance.csv');

disp(' ');
disp('Stage 2 model-based comparison completed.');


%% =====================================================
% LOCAL FUNCTION: SIMULATE TWO-LOOP PI CONTROL
%
% Four FOPDT paths, including cross-interactions.
% Dead time is approximated on a time grid.
% Inputs are limited to [0,10].
% =====================================================

function out = runMVControl( ...
    K,tau,theta,pair,modelType,gainFactor, ...
    refStep,u0,ySS,dt,tEnd,stepTime)

    t = (0:dt:tEnd)';
    N = numel(t);

    % Equilibrium output

    yEq = ySS + K*u0;

    % Controller gains

    Kc = zeros(2,1);
    Ti = zeros(2,1);

    for i = 1:2

        j = pair(i);

        lambda = 3*max(tau(i,j),theta(i,j));

        Kc(i) = gainFactor*tau(i,j)/ ...
            (K(i,j)*(lambda+theta(i,j)));

        Ti(i) = tau(i,j);

    end

    % Output and input histories

    y = zeros(N,2);
    r = zeros(N,2);
    u = zeros(N,2);

    % Each FOPDT path has one dynamic state.
    % States represent deviations from equilibrium.

    x = zeros(2,2);

    % PI integral state in manipulated-variable units

    I = zeros(2,1);

    %% Time Simulation

    for k = 1:N

        % Current outputs

        yCurrent = yEq + sum(x,2);

        y(k,:) = yCurrent';

        % Set-point step

        if t(k) >= stepTime

            rCurrent = yEq + refStep;

        else

            rCurrent = yEq;

        end

        r(k,:) = rCurrent';

        % Control errors

        e = rCurrent-yCurrent;

        % Calculate control outputs

        raw = u0;

        for i = 1:2

            j = pair(i);

            raw(j) = u0(j) + Kc(i)*e(i) + I(i);

        end

        % Saturation: 0 <= infusion <= 10

        uCurrent = min(max(raw,0),10);

        u(k,:) = uCurrent';

        % PI integration with simple anti-windup

        for i = 1:2

            j = pair(i);

            drive = (Kc(i)/Ti(i))*e(i);

            blockedHigh = ...
                (raw(j) > 10 && drive > 0);

            blockedLow = ...
                (raw(j) < 0 && drive < 0);

            if ~(blockedHigh || blockedLow)

                I(i) = I(i) + dt*drive;

            end

        end

        if k == N
            break;
        end

        %% Update all FOPDT paths

        xNext = zeros(2,2);

        for i = 1:2

            for j = 1:2

                % Isolated SISO:
                % remove unpaired interactions

                if strcmp(modelType,'isolated') && ...
                        pair(i) ~= j

                    continue;

                end

                % Delayed input time

                td = t(k)-theta(i,j);

                if td < 0

                    uDelayed = u0(j);

                else

                    % Interpolate previous input history

                    position = td/dt + 1;

                    low = floor(position);

                    low = max(1,min(low,k));

                    high = min(low+1,k);

                    weight = position-low;

                    uDelayed = ...
                        (1-weight)*u(low,j) + ...
                        weight*u(high,j);

                end

                % Exact update of first-order lag
                % for approximately constant input

                a = exp(-dt/tau(i,j));

                xNext(i,j) = ...
                    a*x(i,j) + ...
                    (1-a)*K(i,j)* ...
                    (uDelayed-u0(j));

            end

        end

        x = xNext;

    end

    %% Performance Calculation

    mask = t >= stepTime;

    error = r-y;

    IAE = zeros(1,2);

    for i = 1:2

        IAE(i) = trapz( ...
            t(mask),abs(error(mask,i)));

    end

    %% Return Results

    out.t = t;

    out.y = y;

    out.r = r;

    out.u = u;

    out.Kc = Kc;

    out.Ti = Ti;

    out.IAE = IAE;

end
