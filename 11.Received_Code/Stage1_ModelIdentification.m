

%% 
%% Drug Infusion System - Stage 1
% Based on the uploaded cpc_drug.mdl
% Educational simulation only

clear; clc; close all;

%% 1. Load model

mdl = 'cpc_drug';
load_system(mdl);

patient = [mdl '/Patient'];

ph = get_param(patient,'PortHandles');

% Find the actual blocks connected to Patient
src = cell(1,3);

for k = 1:3
    lineH = get_param(ph.Inport(k),'Line');
    blockH = get_param(lineH,'SrcBlockHandle');
    src{k} = getfullname(blockH);
end

% src{1}: SNP Step
% src{2}: Dopamine Step
% src{3}: Disturbance Constant

%% 2. Experimental conditions

stepTime = 5;
stopTime = 40;

% Simulation-only input magnitudes
stepAmp = [1 1];

ySS = [120 130];

drugNames = {'SNP','DPM'};
outputNames = {'MAP','CO'};

% Values obtained from the original model

Ktrue = [
    -8.9955/1.4993, 3;
     17.9910/1.4993, 5
];

tauFast = [
    0.1, 0.5;
    0.1, 0.5
];

tauSlow = [
    1/1.4993, 2;
    1/1.4993, 5
];

delayTrue = [
    1, 1.75;
    1, 1.75
];

%% 3. Configure To Workspace blocks

wksBlocks = find_system(mdl, ...
    'SearchDepth',1, ...
    'BlockType','ToWorkspace');

%% 4. Initialize results

Kfit = zeros(2,2);
tauFit = zeros(2,2);
thetaFit = zeros(2,2);
RMSE = zeros(2,2);
FitPct = zeros(2,2);

tGrid = (0:0.05:stopTime)';


%% 5. Two independent Step Tests

for j = 1:2

    simIn = Simulink.SimulationInput(mdl);

    % Apply only one drug at a time

    for drug = 1:2

        amp = 0;

        if drug == j
            amp = stepAmp(drug);
        end

        simIn = simIn.setBlockParameter( ...
            src{drug}, 'Time', num2str(stepTime));

        simIn = simIn.setBlockParameter( ...
            src{drug}, 'InitialValue', '0');

        simIn = simIn.setBlockParameter( ...
            src{drug}, 'FinalValue', num2str(amp));

    end

    % Disturbance flag = 0

    simIn = simIn.setBlockParameter( ...
        src{3},'Value','0');

    % Output format

    for b = 1:numel(wksBlocks)
        simIn = simIn.setBlockParameter( ...
            wksBlocks{b}, ...
            'SaveFormat','Timeseries');
    end

    simIn = simIn.setModelParameter( ...
        'StopTime',num2str(stopTime), ...
        'ReturnWorkspaceOutputs','on');

    % Execute original Simulink model

    simOut = sim(simIn);

    MAPdata = simOut.get('MAP');
    COdata = simOut.get('CO');

    data = {MAPdata,COdata};

    figure('Color','w');

    for i = 1:2

        %% 6. Read measured response

        ts = data{i};

        tRaw = double(ts.Time(:));
        yRaw = double(ts.Data(:));

        [tRaw,idx] = unique(tRaw,'stable');
        yRaw = yRaw(idx);

        y = interp1(tRaw,yRaw,tGrid,'linear');

        % Initial value from pre-step measurements

        beforeStep = tGrid < stepTime-0.2;

        y0 = median(y(beforeStep));

        %% 7. Fit FOPDT model

        [K,tau,theta,yFOPDT] = ...
            fitDrugFOPDT(tGrid,y,y0, ...
            stepTime,stepAmp(j));

        Kfit(i,j) = K;
        tauFit(i,j) = tau;
        thetaFit(i,j) = theta;

        %% 8. Calculate theoretical response

        x = max(0, ...
            tGrid-stepTime-delayTrue(i,j));

        tf1 = tauFast(i,j);
        tf2 = tauSlow(i,j);

        shape = 1 - ...
            (tf2*exp(-x/tf2) ...
            -tf1*exp(-x/tf1))/(tf2-tf1);

        shape(tGrid < ...
            stepTime+delayTrue(i,j)) = 0;

        yTheory = ySS(i) + ...
            Ktrue(i,j)*stepAmp(j)*shape;

        %% 9. Evaluate model fitting

        RMSE(i,j) = sqrt(mean( ...
            (y-yFOPDT).^2));

        FitPct(i,j) = 100*(1 - ...
            norm(y-yFOPDT)/ ...
            max(norm(y-mean(y)),eps));

        %% 10. Plot results

        subplot(2,1,i);

        plot(tGrid,y,'Color',[0.7 0.7 0.7]);

        hold on;

        plot(tGrid,yFOPDT,'r','LineWidth',2);

        plot(tGrid,yTheory,'b--','LineWidth',2);

        xline(stepTime,'k:');

        xlabel('Time');
        ylabel(outputNames{i});

        title(sprintf( ...
            '%s -> %s | Fit %.2f%%', ...
            drugNames{j},outputNames{i}, ...
            FitPct(i,j)));

        legend('Measured Patient', ...
               'Identified FOPDT', ...
               'Original Model Theory', ...
               'Step Time', ...
               'Location','best');

        grid on;

    end

end

%% 11. Display all results

names = {'G11';'G12';'G21';'G22'};

Kcol = [Kfit(1,1);
        Kfit(1,2);
        Kfit(2,1);
        Kfit(2,2)];

TauCol = [tauFit(1,1);
          tauFit(1,2);
          tauFit(2,1);
          tauFit(2,2)];

ThetaCol = [thetaFit(1,1);
            thetaFit(1,2);
            thetaFit(2,1);
            thetaFit(2,2)];

FitCol = [FitPct(1,1);
          FitPct(1,2);
          FitPct(2,1);
          FitPct(2,2)];

RMSEcol = [RMSE(1,1);
           RMSE(1,2);
           RMSE(2,1);
           RMSE(2,2)];

Results = table( ...
    names,Kcol,TauCol,ThetaCol,FitCol,RMSEcol);

disp('===== FOPDT IDENTIFICATION RESULTS =====');

disp(Results);

%% 12. RGA analysis

RGA = Kfit .* (inv(Kfit).');

disp('===== IDENTIFIED PROCESS GAIN MATRIX =====');
disp(Kfit);

disp('===== RELATIVE GAIN ARRAY =====');
disp(RGA);

%% Local function: FOPDT fitting

function [K,tau,theta,yhat] = ...
    fitDrugFOPDT(t,y,y0,stepT,M)

    maxDelay = 8;

    opts = optimset( ...
        'Display','off', ...
        'MaxIter',1500, ...
        'MaxFunEvals',3000);

    bestError = Inf;
    bestZ = [];

    % Multiple initial guesses

    for tau0 = [0.5 2 5]

        for delay0 = [0.5 1.5 3]

            z0 = [
                log(tau0), ...
                log(delay0/(maxDelay-delay0))
            ];

            [z,e] = fminsearch( ...
                @(z) fopdtError( ...
                z,t,y,y0,stepT,M,maxDelay), ...
                z0,opts);

            if e < bestError
                bestError = e;
                bestZ = z;
            end
        end
    end

    [~,K,tau,theta,yhat] = ...
        fopdtError(bestZ,t,y,y0, ...
        stepT,M,maxDelay);
end

function [E,K,tau,theta,yhat] = ...
    fopdtError(z,t,y,y0,stepT,M,maxDelay)

    tau = exp(z(1));

    theta = maxDelay/(1+exp(-z(2)));

    if ~isfinite(tau) || tau < 1e-4 || ...
            tau > 1e4

        E = 1e20;
        K = NaN;
        yhat = NaN(size(y));
        return;
    end

    x = max(0,t-stepT-theta);

    shape = 1-exp(-x/tau);

    shape(t < stepT+theta) = 0;

    % Estimate gain using least squares

    denom = shape'*shape;

    if denom < 1e-12

        E = 1e20;
        K = NaN;
        yhat = NaN(size(y));
        return;
    end

    K = (shape'*(y-y0))/(M*denom);

    yhat = y0 + K*M*shape;

    E = mean((y-yhat).^2);
end