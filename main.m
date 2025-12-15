%%% Some classic simulation using EPG-bSSFP
clear; close all; clc;

T1 = [1.471, 1.932]; % {myocardium, flowing blood} in second
T2 = [0.047, 0.275]; % {myocardium, flowing blood} in second
TR = 5e-3; % in second
nRF = 100;


%% (1). Find the optimal FA for best signal intensity

FlipAng = [1:180];
L = length(FlipAng);
SSI_eqn = zeros(L,1);
SSI_epg = zeros(nRF+200, L);

for i = 1:L
    FA = deg2rad(FlipAng(i));
    SSI_eqn(i) = bssfpFunc(1, T1(1), T2(1), TR, FA, 2);

    x = repmat(FA, nRF, 1);
    SSI_epg(:,i) = epg_bssfp(x, T1(1), T2(1), TR);
end

% normalization
nSSI_eqn = SSI_eqn ./ max(SSI_eqn(:));
nSSI_epg = SSI_epg(end, :)' ./ max(SSI_epg(end, :));

figure(1), 
plot(FlipAng,nSSI_eqn, 'b'); axis square; hold on;
plot(FlipAng,nSSI_epg, 'r'); grid on;
legend('Equation', 'EPG');
title('Signal Intensity v.s. Flip Angles');


%% (2). Off-resonance effect
FA_deg = 30;
BW = 1/TR;
df = linspace(-1.5*BW, 1.5*BW, 400);
FAs = deg2rad(ones(nRF,1)*FA_deg);
[Mag, Phs] = epg_bssfp_offres(FAs, 1, 0.2, TR, df);


figure('Color', 'w')
subplot(2, 1, 1)
plot(df,Mag, 'LineWidth', 2);
grid on;
xline([-1/(2*TR), 1/(2*TR)], '--r');
xlabel('Off-Resonance (Hz)');
ylabel('magnetization (|Mxy|)');
title(['bSSFP Frequency Response (TR=' num2str(TR*1000) 'ms, FA=' num2str(FA_deg) ')']);
subtitle('Red lines mark the +/- 1/(2TR) band crossings');

subplot(2,1,2);
plot(df, rad2deg(Phs), 'LineWidth', 2);
grid on;
xlabel('Off-Resonance (Hz)');
ylabel('Phase (Degrees)');
title('Phase Response');




