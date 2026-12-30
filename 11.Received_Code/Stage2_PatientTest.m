
%% ======================================================
% PROCESS CONTROL FINAL TEAM PROJECT
% Stage 2-3: Actual Patient Closed-Loop Test
%
% Original model: cpc_drug.mdl
%
% Diagonal and Cross Pairing
% Closed-Loop Tracking
% Disturbance Rejection
% Open-Loop Comparison
%
% Educational simulation only
%% ======================================================

clear;
clc;
close all;

%% 1. Load Original Patient Model

mdl = 'cpc_drug';

if ~bdIsLoaded(mdl)

    if isempty(which('cpc_drug.mdl')) && ...
       isempty(which('cpc_drug.slx'))

        [file, folder] = uigetfile( ...
            {'*.mdl;*.slx','Simulink Models'}, ...
            'Select cpc_drug.mdl');

        if isequal(file,0)
            error('Model file was not selected.');
        end

        addpath(folder);
    end

    load_system(mdl);
end

assert(getSimulinkBlockHandle( ...
    [mdl '/Patient']) > 0, ...
    'Patient block not found.');

disp('Original Patient model loaded.');


%% 2. Stage 1 Identified Parameters

K = [-5.8899, 3.1254;
     12.0020, 4.9985];

tau = [0.76264, 2.4239;
       0.69053, 5.1042];

theta = [1.0666, 1.8000;
         1.0822, 2.1404];

%% 3. Original Steady-State Model

Ktrue = [
    -8.9955/1.4993, 3;
     17.9910/1.4993, 5
];

ySS = [120; 130];

% Simulation reference only

yTarget = [119; 135];

% Open-loop steady-state input

uTarget = Ktrue \ (yTarget-ySS);

fprintf('\nOpen-loop reference inputs:\n');
fprintf('SNP = %.6f\n',uTarget(1));
fprintf('DPM = %.6f\n',uTarget(2));

assert(all(uTarget >= 0) && ...
       all(uTarget <= 10), ...
       'Test reference requires input outside limits.');


%% 4. Simulation Settings

stepTime = 20;
distTime = 100;
stopTime = 160;

dt = 0.1;
tGrid = (0:dt:stopTime)';

pairings = [1 2;
            2 1];

pairNames = {'Diagonal','Cross'};

% Three simulation conditions
% 1: Closed loop, no disturbance
% 2: Closed loop, disturbance
% 3: Open loop, disturbance

caseNames = {'CL_NoDist', ...
             'CL_Dist', ...
             'OL_Dist'};

enableValues = [1,1,0];
distValues = [0,1,1];

Results = cell(2,3);

%% 5. Create and Run Test Models

for p = 1:2

    pair = pairings(p,:);

    modelName = ['DrugCL_' pairNames{p}];

    fprintf('\n================================\n');
    fprintf('%s Pairing\n',pairNames{p});
    fprintf('================================\n');

    % Build separate Simulink model

    createPatientTestModel( ...
        mdl,modelName, ...
        pair,K,tau,theta, ...
        ySS,yTarget,uTarget, ...
        stepTime,distTime,stopTime);

    %% Run Three Conditions

    for c = 1:3

        fprintf('\nRunning: %s\n',caseNames{c});

        simIn = Simulink.SimulationInput(modelName);

        % Closed loop ON/OFF

        simIn = simIn.setBlockParameter( ...
            [modelName '/EnableCL1'], ...
            'Value',num2str(enableValues(c)));

        simIn = simIn.setBlockParameter( ...
            [modelName '/EnableCL2'], ...
            'Value',num2str(enableValues(c)));

        % Disturbance flag

        simIn = simIn.setBlockParameter( ...
            [modelName '/DisturbanceFlag'], ...
            'FinalValue',num2str(distValues(c)));

        simIn = simIn.setModelParameter( ...
            'StopTime',num2str(stopTime));

        simIn = simIn.setModelParameter( ...
            'ReturnWorkspaceOutputs','on');

        % Simulate actual Patient

        simOut = sim(simIn);

        % Read measured outputs and drug inputs

        MAP = readSignal(simOut,'CL_MAP',tGrid);
        CO  = readSignal(simOut,'CL_CO',tGrid);

        SNP = readSignal(simOut,'CL_SNP',tGrid);
        DPM = readSignal(simOut,'CL_DPM',tGrid);

        Results{p,c} = struct( ...
            't',tGrid, ...
            'MAP',MAP, ...
            'CO',CO, ...
            'SNP',SNP, ...
            'DPM',DPM);

        fprintf('Simulation completed.\n');

    end

end

%% 6. Plot Results

for p = 1:2

    noDist = Results{p,1};
    clDist = Results{p,2};
    olDist = Results{p,3};

    t = tGrid;

    refMAP = ySS(1)*ones(size(t));
    refCO  = ySS(2)*ones(size(t));

    refMAP(t>=stepTime) = yTarget(1);
    refCO(t>=stepTime)  = yTarget(2);

    figure('Color','w', ...
        'Name',[pairNames{p} ' Patient Test']);

    %% MAP Response

    subplot(2,2,1);

    plot(t,clDist.MAP,'r','LineWidth',1.2);
    hold on;

    plot(t,olDist.MAP,'b','LineWidth',1.2);
    plot(t,noDist.MAP,'g','LineWidth',1.2);

    plot(t,refMAP,'k--','LineWidth',1.5);

    legend('Closed Loop + Disturbance', ...
           'Open Loop + Disturbance', ...
           'Closed Loop, No Disturbance', ...
           'Set Point', ...
           'AutoUpdate','off', ...
           'Location','best');

    xline(stepTime,'k:');
    xline(distTime,'m:');

    xlabel('Time');
    ylabel('MAP (mmHg)');

    title('MAP Response');
    grid on;

    %% CO Response

    subplot(2,2,2);

    plot(t,clDist.CO,'r','LineWidth',1.2);
    hold on;

    plot(t,olDist.CO,'b','LineWidth',1.2);
    plot(t,noDist.CO,'g','LineWidth',1.2);

    plot(t,refCO,'k--','LineWidth',1.5);

    legend('Closed Loop + Disturbance', ...
           'Open Loop + Disturbance', ...
           'Closed Loop, No Disturbance', ...
           'Set Point', ...
           'AutoUpdate','off', ...
           'Location','best');

    xline(stepTime,'k:');
    xline(distTime,'m:');

    xlabel('Time');
    ylabel('CO (mL/kg/min)');

    title('CO Response');
    grid on;

    %% SNP Infusion

    subplot(2,2,3);

    plot(t,clDist.SNP,'r','LineWidth',1.2);
    hold on;

    plot(t,olDist.SNP,'b','LineWidth',1.2);

    xline(stepTime,'k:');
    xline(distTime,'m:');

    xlabel('Time');
    ylabel('SNP (ug/kg/min)');

    title('SNP Infusion');

    legend('Closed Loop','Open Loop');
    grid on;

    %% DPM Infusion

    subplot(2,2,4);

    plot(t,clDist.DPM,'r','LineWidth',1.2);
    hold on;

    plot(t,olDist.DPM,'b','LineWidth',1.2);

    xline(stepTime,'k:');
    xline(distTime,'m:');

    xlabel('Time');
    ylabel('DPM (ug/kg/min)');

    title('DPM Infusion');

    legend('Closed Loop','Open Loop');
    grid on;

    sgtitle([pairNames{p} ...
        ' - Actual Patient Closed-Loop Test']);

end

%% 7. Disturbance Performance Calculation

Pairing = strings(2,1);

CL_IAE_MAP = zeros(2,1);
OL_IAE_MAP = zeros(2,1);

CL_IAE_CO = zeros(2,1);
OL_IAE_CO = zeros(2,1);

CL_Peak_MAP = zeros(2,1);
OL_Peak_MAP = zeros(2,1);

CL_Peak_CO = zeros(2,1);
OL_Peak_CO = zeros(2,1);

CL_Final_MAP = zeros(2,1);
CL_Final_CO = zeros(2,1);

for p = 1:2

    Pairing(p) = string(pairNames{p});

    cl = Results{p,2};
    ol = Results{p,3};

    mask = tGrid >= distTime;

    t = tGrid(mask);

    eCL_MAP = yTarget(1)-cl.MAP(mask);
    eOL_MAP = yTarget(1)-ol.MAP(mask);

    eCL_CO = yTarget(2)-cl.CO(mask);
    eOL_CO = yTarget(2)-ol.CO(mask);

    % Integrated Absolute Error

    CL_IAE_MAP(p) = trapz(t,abs(eCL_MAP));
    OL_IAE_MAP(p) = trapz(t,abs(eOL_MAP));

    CL_IAE_CO(p) = trapz(t,abs(eCL_CO));
    OL_IAE_CO(p) = trapz(t,abs(eOL_CO));

    % Peak deviation from setpoint

    CL_Peak_MAP(p) = max(abs(eCL_MAP));
    OL_Peak_MAP(p) = max(abs(eOL_MAP));

    CL_Peak_CO(p) = max(abs(eCL_CO));
    OL_Peak_CO(p) = max(abs(eOL_CO));

    % Final error averaged over final 10 time units

    tail = tGrid >= stopTime-10;

    CL_Final_MAP(p) = ...
        yTarget(1)-mean(cl.MAP(tail));

    CL_Final_CO(p) = ...
        yTarget(2)-mean(cl.CO(tail));

end

%% 8. Display Comparison

Performance = table( ...
    Pairing, ...
    CL_IAE_MAP,OL_IAE_MAP, ...
    CL_IAE_CO,OL_IAE_CO, ...
    CL_Peak_MAP,OL_Peak_MAP, ...
    CL_Peak_CO,OL_Peak_CO, ...
    CL_Final_MAP,CL_Final_CO);

disp(' ');
disp('============================================');

disp('ACTUAL PATIENT DISTURBANCE RESULTS');

disp('============================================');

disp(Performance);

%% 9. Display Completion

disp(' ');
disp('STAGE 2-3 PATIENT TEST COMPLETED');


%% ======================================================
% LOCAL FUNCTION 1: CREATE CLOSED-LOOP SIMULINK MODEL
%% ======================================================

function createPatientTestModel( ...
    original,newModel,pair,K,tau,theta, ...
    ySS,yTarget,uTarget, ...
    stepTime,distTime,stopTime)

    if bdIsLoaded(newModel)
        close_system(newModel,0);
    end

    new_system(newModel);

    % Numerical solver

    set_param(newModel, ...
        'Solver','ode45', ...
        'StopTime',num2str(stopTime), ...
        'MaxStep','0.1');

    %% Copy Original Patient Subsystem

    add_block( ...
        [original '/Patient'], ...
        [newModel '/Patient'], ...
        'Position',[1100 250 1300 430]);
    % Set the noise block sample time explicitly (removes a warning; results unchanged)
    set_param([newModel '/Patient/Transducer Noise/White Noise'],'SampleTime','0.08');
    set_param([newModel '/Patient/Flowmeter Noise/White Noise'],'SampleTime','0.1');

    %% Create MAP and CO Controllers

    for i = 1:2

        j = pair(i);

        row = 60+(i-1)*400;

        % Initial PI tuning

        lambda = 3*max(tau(i,j),theta(i,j));

        Kc = tau(i,j)/ ...
            (K(i,j)*(lambda+theta(i,j)));

        Ti = tau(i,j);

        Ki = Kc/Ti;

        % Positive anti-windup back-calculation gain

        Kaw = 1/max(Ti,0.2);

        % Block names

        ref = sprintf('Ref%d',i);
        err = sprintf('Error%d',i);
        kp  = sprintf('Kp%d',i);
        ki  = sprintf('Ki%d',i);

        intSum = sprintf('IntSum%d',i);
        integrator = sprintf('Integrator%d',i);

        bias = sprintf('Bias%d',i);
        raw = sprintf('RawDose%d',i);
        sat = sprintf('SatDose%d',i);

        awSum = sprintf('AWSum%d',i);
        awGain = sprintf('AWGain%d',i);

        choice = sprintf('DoseChoice%d',i);
        enable = sprintf('EnableCL%d',i);

        openDose = sprintf('OpenDose%d',i);

        %% Add Blocks

        mk(newModel,'simulink/Sources/Step', ...
            ref,[30 row 80 row+30]);

        mk(newModel,'simulink/Math Operations/Sum', ...
            err,[130 row 160 row+30]);

        mk(newModel,'simulink/Math Operations/Gain', ...
            kp,[210 row-45 270 row-15]);

        mk(newModel,'simulink/Math Operations/Gain', ...
            ki,[210 row+75 270 row+105]);

        mk(newModel,'simulink/Math Operations/Sum', ...
            intSum,[310 row+80 340 row+110]);

        mk(newModel,'simulink/Continuous/Integrator', ...
            integrator,[375 row+80 410 row+110]);

        mk(newModel,'simulink/Sources/Constant', ...
            bias,[375 row-50 410 row-20]);

        mk(newModel,'simulink/Math Operations/Sum', ...
            raw,[460 row 490 row+60]);

        mk(newModel,'simulink/Discontinuities/Saturation', ...
            sat,[530 row+10 570 row+50]);

        mk(newModel,'simulink/Math Operations/Sum', ...
            awSum,[610 row+100 640 row+130]);

        mk(newModel,'simulink/Math Operations/Gain', ...
            awGain,[680 row+100 730 row+130]);

        mk(newModel,'simulink/Signal Routing/Switch', ...
            choice,[850 row+10 890 row+60]);

        mk(newModel,'simulink/Sources/Constant', ...
            enable,[755 row-45 795 row-15]);

        mk(newModel,'simulink/Sources/Step', ...
            openDose,[755 row+105 805 row+135]);

        %% Configure Reference

        set_param([newModel '/' ref], ...
            'Time',num2str(stepTime), ...
            'InitialValue',num2str(ySS(i)), ...
            'FinalValue',num2str(yTarget(i)));

        %% Configure PI Controller

        set_param([newModel '/' err], ...
            'Inputs','+-');

        set_param([newModel '/' kp], ...
            'Gain',num2str(Kc,16));

        set_param([newModel '/' ki], ...
            'Gain',num2str(Ki,16));

        set_param([newModel '/' intSum], ...
            'Inputs','++');

        set_param([newModel '/' bias], ...
            'Value','0');

        set_param([newModel '/' raw], ...
            'Inputs','+++');

        %% Input Saturation

        set_param([newModel '/' sat], ...
            'UpperLimit','10', ...
            'LowerLimit','0');

        %% Anti-Windup

        set_param([newModel '/' awSum], ...
            'Inputs','+-');

        set_param([newModel '/' awGain], ...
            'Gain',num2str(Kaw,16));

        %% Closed-Loop / Open-Loop Switch

        set_param([newModel '/' choice], ...
            'Threshold','0.5');

        set_param([newModel '/' enable], ...
            'Value','1');

        set_param([newModel '/' openDose], ...
            'Time',num2str(stepTime), ...
            'InitialValue','0', ...
            'FinalValue',num2str(uTarget(j),16));

        %% Connect Reference and Error

        add_line(newModel, ...
            [ref '/1'],[err '/1']);

        add_line(newModel, ...
            ['Patient/' num2str(i)], ...
            [err '/2']);

        %% Connect P and I Terms

        add_line(newModel, ...
            [err '/1'],[kp '/1']);

        add_line(newModel, ...
            [err '/1'],[ki '/1']);

        add_line(newModel, ...
            [ki '/1'],[intSum '/1']);

        add_line(newModel, ...
            [intSum '/1'],[integrator '/1']);

        %% Connect Raw Dose

        add_line(newModel, ...
            [bias '/1'],[raw '/1']);

        add_line(newModel, ...
            [kp '/1'],[raw '/2']);

        add_line(newModel, ...
            [integrator '/1'],[raw '/3']);

        add_line(newModel, ...
            [raw '/1'],[sat '/1']);

        %% Connect Anti-Windup

        add_line(newModel, ...
            [sat '/1'],[awSum '/1']);

        add_line(newModel, ...
            [raw '/1'],[awSum '/2']);

        add_line(newModel, ...
            [awSum '/1'],[awGain '/1']);

        add_line(newModel, ...
            [awGain '/1'],[intSum '/2']);

        %% Connect Mode Switch

        add_line(newModel, ...
            [sat '/1'],[choice '/1']);

        add_line(newModel, ...
            [enable '/1'],[choice '/2']);

        add_line(newModel, ...
            [openDose '/1'],[choice '/3']);

        % Connect to appropriate drug input

        add_line(newModel, ...
            [choice '/1'], ...
            ['Patient/' num2str(j)]);

        % Log actual drug infusion

        if j == 1
            doseName = 'LogSNP';
            varName = 'CL_SNP';
        else
            doseName = 'LogDPM';
            varName = 'CL_DPM';
        end

        mk(newModel, ...
            'simulink/Sinks/To Workspace', ...
            doseName, ...
            [955 row+20 1040 row+45]);

        set_param([newModel '/' doseName], ...
            'VariableName',varName, ...
            'SaveFormat','Timeseries');

        add_line(newModel, ...
            [choice '/1'],[doseName '/1']);

    end

    %% Add Disturbance Flag

    mk(newModel,'simulink/Sources/Step', ...
        'DisturbanceFlag',[960 890 1010 920]);

    set_param([newModel '/DisturbanceFlag'], ...
        'Time',num2str(distTime), ...
        'InitialValue','0', ...
        'FinalValue','1');

    add_line(newModel, ...
        'DisturbanceFlag/1','Patient/3');

    %% Log MAP and CO

    mk(newModel,'simulink/Sinks/To Workspace', ...
        'LogMAP',[1420 290 1500 320]);

    mk(newModel,'simulink/Sinks/To Workspace', ...
        'LogCO',[1420 380 1500 410]);

    set_param([newModel '/LogMAP'], ...
        'VariableName','CL_MAP', ...
        'SaveFormat','Timeseries');

    set_param([newModel '/LogCO'], ...
        'VariableName','CL_CO', ...
        'SaveFormat','Timeseries');

    add_line(newModel, ...
        'Patient/1','LogMAP/1');

    add_line(newModel, ...
        'Patient/2','LogCO/1');

    fprintf('Created model: %s\n',newModel);

end


%% ======================================================
% LOCAL FUNCTION 2: ADD SIMULINK BLOCK
%% ======================================================

function mk(model,library,name,position)

    add_block(library, ...
        [model '/' name], ...
        'Position',position);

end


%% ======================================================
% LOCAL FUNCTION 3: READ SIMULATION OUTPUT
%% ======================================================

function y = readSignal(simOut,varName,tGrid)

    ts = simOut.get(varName);

    t = double(ts.Time(:));
    data = double(ts.Data(:));

    [t,idx] = unique(t,'stable');

    data = data(idx);

    y = interp1(t,data,tGrid, ...
        'linear','extrap');

end
