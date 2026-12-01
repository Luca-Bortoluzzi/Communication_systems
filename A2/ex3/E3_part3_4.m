%% Exercise 3 - Part 3
clc;
clear;
close all;
%Values from previous part 2 to make the code run
B = 36000000;
SNR_dB = 20.7152;

%% DVB-S2X MODCOD Lookup Table (ETSI EN 302 307-2, Slide 40)
modcod_names = { ...
    'QPSK 2/9'; 'QPSK 13/45'; 'QPSK 9/20'; 'QPSK 11/20'; ...
    '8APSK 5/9-L'; '8APSK 26/45-L'; '8PSK 23/36'; '8PSK 25/36'; '8PSK 13/18'; ...
    '16APSK 1/2-L'; '16APSK 8/15-L'; '16APSK 5/9-L'; '16APSK 26/45'; ...
    '16APSK 3/5'; '16APSK 3/5-L'; '16APSK 28/45'; '16APSK 23/36'; ...
    '16APSK 2/3-L'; '16APSK 25/36'; '16APSK 13/18'; '16APSK 7/9'; '16APSK 77/90'; ...
    '32APSK 2/3-L'; '32APSK 32/45'; '32APSK 11/15'; '32APSK 7/9'; ...
    '64APSK 32/45-L'; '64APSK 11/15'; '64APSK 7/9'; '64APSK 4/5'; '64APSK 5/6'; ...
    '128APSK 3/4'; '128APSK 7/9'; ...
    '256APSK 29/45-L'; '256APSK 2/3-L'; '256APSK 31/45-L'; ...
    '256APSK 32/45'; '256APSK 11/15-L'; '256APSK 3/4'};

eta_spec_vec = [ ...
    0.434841; 0.567805; 0.889135; 1.088581; ...
    1.647211; 1.713601; 1.896173; 2.062148; 2.145136; ...
    1.972253; 2.104850; 2.193247; 2.281645; ...
    2.370043; 2.370043; 2.458441; 2.524739; ...
    2.635236; 2.745734; 2.856231; 3.077225; 3.386618; ...
    3.291954; 3.510192; 3.620536; 3.841226; ...
    4.206428; 4.338659; 4.603122; 4.735354; 4.936639; ...
    5.163248; 5.355556; ...
    5.065690; 5.241514; 5.417338; ...
    5.593162; 5.768987; 5.900855];

req_EsN0_dB = [ ...
    -2.85; -2.03; 0.22; 1.45; ...
    4.73;  5.13; 6.12; 7.02; 7.49; ...
    5.97;  6.55; 6.84; 7.51; ...
    7.80;  7.41; 8.10; 8.38; ...
    8.43;  9.27; 9.71; 10.65; 11.99; ...
    11.10; 11.75; 12.17; 13.05; ...
    13.98; 14.81; 15.47; 15.87; 16.55; ...
    17.73; 18.53; ...
    16.98; 17.24; 18.10; ...
    18.59; 18.84; 19.57];

%% 3.3.1
% Under alpha = 0: Rs = B and Es/N0 = SNR
EsN0_avail_dB = SNR_dB;

% Filter all MODCODs whose required Es/N0 does not exceed the available Es/N0
valid_idx = find(req_EsN0_dB <= EsN0_avail_dB);

if isempty(valid_idx)
    error('Available Es/N0 is below the minimum supported MODCOD threshold.');
end

% Select the supported MODCOD with the maximum spectral efficiency
[~, best_sub_idx] = max(eta_spec_vec(valid_idx));
best_idx = valid_idx(best_sub_idx);

selected_MODCOD = modcod_names{best_idx};
eta_best        = eta_spec_vec(best_idx);
req_EsN0_best   = req_EsN0_dB(best_idx);
link_margin_dB  = EsN0_avail_dB - req_EsN0_best;

%% 3.3.2-3-4
Rs = B;                                 % Symbol rate [sym/s] (alpha = 0)
Rb = Rs * eta_best;                     % Achievable bit rate [bit/s]

R_HD = 5e6;                             % Average bit rate per HD channel [bit/s]
N_HD_channels = floor(Rb / R_HD);       % Integer number of simultaneous HD channels

SNR_lin = 10^(SNR_dB / 10);             % Linear SNR
C = B * log2(1 + SNR_lin);              % Shannon channel capacity [bit/s]

efficiency_vs_shannon = (Rb / C) * 100; % Percentage of Shannon limit achieved

%% 3.3.5
fig1 = figure(1); 

b = bar([Rb / 1e6, C / 1e6], 0.5);
b.FaceColor = 'flat';
b.CData(1, :) = [0.00, 0.45, 0.74]; 
b.CData(2, :) = [0.85, 0.33, 0.10]; 

grid on;
set(gca, 'XTickLabel', {sprintf('Achievable Bit Rate R_b\n(%s)', selected_MODCOD), ...
    'Shannon Capacity C'});
ylabel('Data Rate [Mbit/s]');
title(sprintf('DVB-S2X Bit Rate vs. Shannon Limit (B = %.0f MHz, SNR = %.2f dB)', ...
    B / 1e6, SNR_dB));
ylim([0, (C / 1e6) * 1.18]);

text(1, Rb / 1e6 + 5, sprintf('%.2f Mbit/s\n(%.1f%% of C | %d HD ch.)', ...
    Rb / 1e6, efficiency_vs_shannon, N_HD_channels), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');
text(2, C / 1e6 + 5, sprintf('%.2f Mbit/s\n(Theoretical Bound)', C / 1e6), ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold');


exportgraphics(fig1, "A2_3_3_1.png", 'Resolution', 300);
% Comments about the obtained results
%    Proximity to the Shannon Limit (~84.3% Efficiency):
%    With an available SNR (= Es/N0) of 13.52 dB over B = 36 MHz, the highest
%    supported DVB-S2X MODCOD is 32APSK 7/9 (required Es/N0 = 13.05 dB,
%    spectral efficiency = 3.841226 bit/symbol), yielding Rb = 138.28 Mbit/s.
%    Compared to the theoretical Shannon capacity C = 163.95 Mbit/s, the
%    system achieves 84.34% of the channel limit, confirming the strong error-
%    correcting performance of the concatenated LDPC + BCH codes in DVB-S2X.
%
%    MODCOD Discretization and Residual Link Margin:
%    Unlike Shannon capacity C, which scales continuously with SNR, a practical
%    receiver must lock onto a discrete MODCOD profile. Because our SNR
%    (13.52 dB) falls 0.46 dB short of the next entry in the table (64APSK
%    32/45-L, requiring 13.98 dB), the system operates with a 0.47 dB link
%    margin above the 32APSK 7/9 threshold. While this margin leaves some
%    spectral capacity unused under clear-sky conditions, it provides valuable
%    resilience against minor atmospheric or pointing fluctuations.
%
%    Idealized Modeling Assumptions and Broadcast Capacity:
%    At 5 Mbit/s per channel, Rb = 138.28 Mbit/s supports 27 simultaneous HD
%    television channels (with 3.28 Mbit/s of residual capacity). In an actual
%    operational link, however, a non-zero roll-off factor (typically alpha =
%    0.05 to 0.20), physical-layer framing overhead (PLFRAME headers and phase-
%    tracking pilots needed for 32APSK), and transport stream encapsulation
%    would slightly reduce the net user throughput.


%% Exercise 3 - Part 4

%% Ex 3.4.1 - Parametric Sweep Setup & Transmit Power Variation
% The transmitted power is varied from 10 W to 250 W to evaluate low-power 
% and high-power operating regimes of the satellite transponder.
% The bandwidth is varied from 5 MHz to 100 MHz to cover narrowband and 
% wideband carrier allocations. Nominal link budget parameters remain fixed 
% when sweeping the other variable.

PTX0 = 100;                     % Nominal transmitted power [W]
PTX1 = 10:1:250;                % Transmitted power sweep vector [W]

PTX1_dBW = 10*log10(PTX1);      % Transmitted power sweep in dBW
B_MHz = 5:0.5:100;              % Bandwidth sweep vector [MHz]
B = B_MHz * 1e6;                % Bandwidth sweep vector [Hz]
B_0 = 36e6;                     % Nominal channel bandwidth [Hz]

% Preallocate arrays for spectral efficiency and bit rate vs. P_TX
diff_Rb_PTX  = zeros(size(PTX1));
diff_eta_PTX = zeros(size(PTX1));

% Compute achievable bit rate across the transmitted power range (fixed B = B_0)
for i = 1:length(PTX1)
    % Scale nominal SNR linearly with the transmit power ratio
    SNR_curr_dB = SNR_dB + 10*log10(PTX1(i) / PTX0);

    % Identify all DVB-S2X MODCODs supported at the current Es/N0 (= SNR)
    valid_idx = find(req_EsN0_dB <= SNR_curr_dB);
    if ~isempty(valid_idx)
        % Select the supported MODCOD maximizing spectral efficiency
        [max_eta, ~] = max(eta_spec_vec(valid_idx));
        diff_eta_PTX(i) = max_eta;
        diff_Rb_PTX(i)  = max_eta * B_0;    % Bit rate for roll-off alpha = 0
    else
        % Link outage: SNR falls below the lowest supported MODCOD threshold
        diff_eta_PTX(i) = 0;
        diff_Rb_PTX(i)  = 0; 
    end
end

%% 3.4.2 - Plot: Achievable Bit Rate vs. Transmitted Power
fig2 = figure(2); 

plot(PTX1, diff_Rb_PTX / 1e6, 'b-', 'LineWidth', 2);
grid on;
xlabel('Transmitted Power P_{TX} [W]');
ylabel('Achievable Bit Rate R_b [Mbit/s]');
title('Exercise 3.4 - Bit Rate vs Transmitted Power P_{TX} (B = 36 MHz)');
yline(Rb / 1e6, '--r', 'Nominal Operating Point');

exportgraphics(fig2, "A2_3_4_PTX.png", 'Resolution', 300);

% Comments on Bit Rate vs. Transmitted Power (3.4.2):
%  - Staircase Behavior: Because the symbol rate Rs = B_0 is fixed, the
%    achievable bit rate increases in discrete steps whenever the SNR crosses
%    the Es/N0 threshold of a higher-order DVB-S2X MODCOD.
%  - Diminishing Returns at High Power: Due to the logarithmic relationship
%    between power in watts and SNR in dB, large power increments at the top
%    end yield progressively smaller SNR gains, eventually saturating once the
%    highest table entry (256APSK 3/4, 5.90 bit/s/Hz) is reached.

%% 3.4.3 - Bandwidth Sweep & Plot: Achievable Bit Rate vs. Bandwidth
% Preallocate arrays for spectral efficiency and bit rate vs. Bandwidth
diff_Rb_B  = zeros(size(B));
diff_eta_B = zeros(size(B));

% Compute achievable bit rate across the bandwidth range (fixed P_TX = PTX0)
for j = 1:length(B)
    % Thermal noise power scales linearly with B (N = k*T_sys*B), reducing SNR
    SNR_curr_dB = SNR_dB - 10*log10(B(j) / B_0);
    
    % Identify all DVB-S2X MODCODs supported at the current Es/N0 (= SNR)
    valid_idx = find(req_EsN0_dB <= SNR_curr_dB);
    if ~isempty(valid_idx)
        % Select the supported MODCOD maximizing spectral efficiency
        max_eta = max(eta_spec_vec(valid_idx));
        diff_eta_B(j) = max_eta;
        diff_Rb_B(j)  = max_eta * B(j);     % Bit rate scales with both eta and B
    end
end

fig3 = figure(3); 
plot(B_MHz, diff_Rb_B / 1e6, 'm-', 'LineWidth', 2); 
hold on;
plot(B_0 / 1e6, Rb / 1e6, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
yline(Rb / 1e6, '--r', 'Nominal Operating Point', 'LineWidth', 1.2); 
hold off;
grid on; 
xlabel('Bandwidth B [MHz]'); 
ylabel('Achievable Bit Rate R_b [Mbit/s]');
title(sprintf('Exercise 3.4 - Bit Rate vs Bandwidth B (P_{TX} = %d W)', PTX0)); 
legend('Achievable R_b', 'Nominal Point', 'Location', 'southeast');

exportgraphics(fig3, "A2_3_4_B.png", 'Resolution', 300);

% Comments on Bit Rate vs. Bandwidth (3.4.3):
%  - Sawtooth / Piecewise-Linear Trend: Widening the bandwidth increases the
%    symbol rate (Rs = B), causing R_b to grow linearly while a given MODCOD
%    remains valid. However, higher noise power lowers SNR, forcing periodic
%    downward jumps whenever the link steps down to a more robust MODCOD.
%  - Bandwidth-Limited vs. Power-Limited Regimes: At narrow bandwidths, high
%    SNR saturates the highest available MODCOD (256APSK 3/4), making the link
%    strictly bandwidth-limited. At wide bandwidths, the net throughput gain
%    flattens out as the system transitions into the power-limited regime.