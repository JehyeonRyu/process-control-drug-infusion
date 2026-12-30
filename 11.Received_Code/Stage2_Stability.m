
%% =====================================================
% PROCESS CONTROL FINAL TEAM PROJECT
% Stage 2-2: Closed-Loop Stability Analysis
%
% FOPDT Model + PI Controllers
% Diagonal vs Cross Pairing
% Initial Tuning vs Detuning
%
% Educational simulation only
% Control System Toolbox required
%% =====================================================

clear;
clc;
close all;

%% 1. Identified Transfer Function Parameters

% Rows: MAP, CO
% Columns: SNP, DPM

K = [-5.8899, 3.1254;
     12.0020, 4.9985];

tau = [0.76264, 2.4239;
       0.69053, 5.1042];

theta = [1.0666, 1.8000;
         1.0822, 2.1404];

%% 2. Build FOPDT Transfer Functions

G = cell(2,2);

for i = 1:2

    for j = 1:2

        G{i,j} = tf( ...
            K(i,j), ...
            [tau(i,j), 1], ...
            'InputDelay', theta(i,j));

    end

end

disp('===== IDENTIFIED PROCESS MODEL =====');

for i = 1:2
    for j = 1:2
        fprintf('G%d%d:\n',i,j);
        disp(G{i,j});
    end
end

%% 3. Relative Gain Array

RGA = K .* (inv(K).');

disp('===== RGA MATRIX =====');
disp(RGA);

%% 4. Pairing and Tuning Conditions

% Pairing rows indicate manipulated input
% used to control MAP and CO respectively.

pairings = [1 2;
            2 1];

pairNames = {'Diagonal','Cross'};

% Original PI gains and 50% detuning

gainFactors = [1.0, 0.5];

tuneNames = {'Original','Detuned'};

% Padé approximation orders

padeOrders = [2 4 6];

%% 5. Initialize Results

CaseName = strings(0,1);

LoopNumber = [];

GM = [];
GMdB = [];
PM = [];
DelayMargin = [];
StableFlag = [];

PoleCase = strings(0,1);

MaxRealPole2 = [];
MaxRealPole4 = [];
MaxRealPole6 = [];

%% 6. Stability Analysis

for p = 1:2

    pair = pairings(p,:);

    % Reorder plant inputs to match
    % controller 1 -> output 1
    % controller 2 -> output 2

    P = [G{1,pair(1)}, G{1,pair(2)};
         G{2,pair(1)}, G{2,pair(2)}];

    for d = 1:2

        gainFactor = gainFactors(d);

        %% 6.1 PI Controller Parameters

        Ccell = cell(1,2);

        fprintf('\n================================\n');

        fprintf('%s Pairing - %s Tuning\n', ...
            pairNames{p}, tuneNames{d});

        fprintf('================================\n');

        for i = 1:2

            j = pair(i);

            lambda = 3*max( ...
                tau(i,j),theta(i,j));

            Kc = gainFactor*tau(i,j)/ ...
                (K(i,j)*(lambda+theta(i,j)));

            Ti = tau(i,j);

            Ccell{i} = tf( ...
                Kc*[Ti 1], ...
                [Ti 0]);

            fprintf('\nLoop %d\n',i);

            fprintf('Input = %d\n',j);
            fprintf('Kc = %.6f\n',Kc);
            fprintf('Ti = %.6f\n',Ti);

        end

        %% 6.2 Controller Matrix

        C = [Ccell{1}, tf(0);
             tf(0), Ccell{2}];

        % Open-loop MIMO transfer matrix
        % Exact time delays are retained.

        L = P*C;

        %% 6.3 MIMO Stability Margins

        % allmargin computes loop-at-a-time
        % margins with other loops closed.

        fprintf('\n--- Single-Loop Stability (other loop open) ---\n');
        for i = 1:2
            S = allmargin(L(i,i));
            fprintf('Loop %d: GM = %.4f, PM = %.2f deg, DelayMargin = %.4f, Stable = %d\n', ...
                i, smallestMargin(S.GainMargin), smallestMargin(S.PhaseMargin), ...
                smallestMargin(S.DelayMargin), S.Stable);
        end

        M = allmargin(L);

        fprintf('\n--- MIMO Stability Margins ---\n');

        for i = 1:2

            gm = smallestMargin(M(i).GainMargin);
            pm = smallestMargin(M(i).PhaseMargin);

            dm = smallestMargin(M(i).DelayMargin);

            stable = M(i).Stable;

            fprintf('\nLoop %d\n',i);

            fprintf('Gain Margin = %s\n', ...
                mat2str(M(i).GainMargin,5));

            fprintf('Phase Margin = %s deg\n', ...
                mat2str(M(i).PhaseMargin,5));

            fprintf('Delay Margin = %s\n', ...
                mat2str(M(i).DelayMargin,5));

            fprintf('Nominal stable flag = %g\n', ...
                stable);

            % Save results

            CaseName(end+1,1) = ...
                string(pairNames{p}) + "_" + ...
                string(tuneNames{d});

            LoopNumber(end+1,1) = i;

            GM(end+1,1) = gm;

            GMdB(end+1,1) = 20*log10(gm);

            PM(end+1,1) = pm;

            DelayMargin(end+1,1) = dm;

            StableFlag(end+1,1) = stable;

        end

        %% 6.4 Padé Approximation and Pole Analysis

        fprintf('\n--- Closed-Loop Pole Analysis ---\n');

        poleResults = zeros(1,3);

        for n = 1:numel(padeOrders)

            order = padeOrders(n);

            % Apply Padé to each transfer path

            Ga = cell(2,2);

            for i = 1:2
                for j = 1:2

                    Ga{i,j} = pade(G{i,j},order);

                end
            end

            % Reorder the plant according to pairing

            Pa = [Ga{1,pair(1)}, Ga{1,pair(2)};
                  Ga{2,pair(1)}, Ga{2,pair(2)}];

            % Closed-loop transfer matrix

            La = ss(Pa*C);

            Ta = feedback(La,eye(2));

            Ta = minreal(Ta,1e-7);

            poles = pole(Ta);

            maxReal = max(real(poles));

            poleResults(n) = maxReal;

            fprintf('\nPade Order = %d\n',order);

            fprintf('Maximum Real Pole = %.6f\n', ...
                maxReal);

            fprintf('Approximate Closed-Loop Stable = %d\n', ...
                isstable(Ta));

        end

        % Save pole results

        PoleCase(end+1,1) = ...
            string(pairNames{p}) + "_" + ...
            string(tuneNames{d});

        MaxRealPole2(end+1,1) = poleResults(1);

        MaxRealPole4(end+1,1) = poleResults(2);

        MaxRealPole6(end+1,1) = poleResults(3);

        %% 6.5 Bode and Nyquist Plots

        % Plot paired SISO open-loop responses
        % for the original tuning only.
        %
        % Full MIMO margins are calculated
        % above using allmargin(L).


        %% 6.5 Bode and Nyquist Plots

        if d == 1

            % Finite frequency range
            w = logspace(-2,0.7,600);

            % Bode Plot
            figure('Color','w');

            bode(L(1,1),L(2,2),w);

            grid on;

            sgtitle([pairNames{p} ...
                ' Pairing - Bode Plot']);

            % Frequency responses
            H1 = squeeze(freqresp(L(1,1),w));
            H2 = squeeze(freqresp(L(2,2),w));

            % Nyquist visualization
            figure('Color','w');

            plot(real(H1),imag(H1),'b-', ...
                'LineWidth',1.5);

            hold on;

            plot(real(H1),-imag(H1),'b--', ...
                'LineWidth',1.2);

            plot(real(H2),imag(H2),'r-', ...
                'LineWidth',1.5);

            plot(real(H2),-imag(H2),'r--', ...
                'LineWidth',1.2);

            % Critical point
            plot(-1,0,'kx','MarkerSize',10, ...
                'LineWidth',2);

            xline(0,'k:');
            yline(0,'k:');

            xlabel('Real Axis');
            ylabel('Imaginary Axis');

            title([pairNames{p} ...
                ' Pairing - Nyquist Plot']);

            legend('Loop 1 (+w)', ...
                'Loop 1 (-w)', ...
                'Loop 2 (+w)', ...
                'Loop 2 (-w)', ...
                'Critical Point (-1,0)', ...
                'Location','best');

            xlim([-3 3]);
            ylim([-5 5]);

            axis equal;
            grid on;

        end


    end

end

%% 7. Stability Margin Summary

MarginResults = table( ...
    CaseName,LoopNumber,GM,GMdB,PM, ...
    DelayMargin,StableFlag, ...
    'VariableNames', ...
    {'Case','Loop','GM','GM_dB', ...
     'PM_deg','DelayMargin','StableFlag'});

disp(' ');
disp('=========================================');
disp('STABILITY MARGIN RESULTS');
disp('=========================================');

disp(MarginResults);

%% 8. Closed-Loop Pole Summary

PoleResults = table( ...
    PoleCase,MaxRealPole2, ...
    MaxRealPole4,MaxRealPole6, ...
    'VariableNames', ...
    {'Case','Pade2','Pade4','Pade6'});

disp(' ');
disp('=========================================');
disp('CLOSED-LOOP POLE RESULTS');
disp('=========================================');

disp(PoleResults);

%% 9. Save Tables

writetable(MarginResults, ...
    'Stage2_StabilityMargins.csv');

writetable(PoleResults, ...
    'Stage2_PoleResults.csv');

disp(' ');
disp('STAGE 2 STABILITY ANALYSIS COMPLETED');


%% =====================================================
% Local Function
%% =====================================================

function value = smallestMargin(values)

    if isempty(values)

        value = NaN;

    else

        value = min(values(:));

    end

end
