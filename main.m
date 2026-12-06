clear
clc
close all

%% Load data

load sana.mat;
ssana = euv;
fssana = fsamp;
ysana = y ./ ssana;

load danno_1.mat;
sd1 = euv;
fsd1 = fsamp;
yd1 = y ./ sd1;

load danno_2.mat;
sd2 = euv;
fsd2 = fsamp;
yd2 = y ./ sd2;

% Sana
dt_sana = 1/fssana;
N_sana = size(ysana,1);
t_sana = (0:N_sana-1)*dt_sana;

% Danno 1
dt_d1 = 1/fsd1;
N_d1 = size(yd1,1);
t_d1 = (0:N_d1-1)*dt_d1;

% Danno 2
dt_d2 = 1/fsd2;
N_d2 = size(yd2,1);
t_d2 = (0:N_d2-1)*dt_d2;

%% Plot data

figure;

subplot(3,1,1)
plot(t_sana, ysana(:,1),'b')
title('Struttura Sana')
xlabel('Tempo [s]')
ylabel('a [m/s^2]')
grid on
xlim([0 t_sana(end)])

subplot(3,1,2)
plot(t_d1, yd1(:,1),'b')
title('Danno 1')
xlabel('Tempo [s]')
ylabel('a [m/s^2]')
grid on
xlim([0 t_d1(end)])

subplot(3,1,3)
plot(t_d2, yd2(:,1),'b')
title('Danno 2')
xlabel('Tempo [s]')
ylabel('a [m/s^2]')
grid on
xlim([0 t_d2(end)])

%% FDD - Sana

% Colors
c_sana = [0     0.447 0.741];
c_d1   = [0.466 0.674 0.188];
c_d2   = [0.85  0     0    ];

% Extra frequencies marked with X
mark_x_sana = 25;
mark_x_d1   = [136.5 138 200];
mark_x_d2   = 25;

N_sens = size(ysana,2);

window = hann(4096);
noverlap = 2048;
nfft = 4096;

[~, f_sana] = cpsd(ysana(:,1), ysana(:,1), window, noverlap, nfft, fssana);
N_freq = length(f_sana);

S_sana = zeros(N_sens, N_sens, N_freq);
SV1_sana = zeros(N_freq,1);
MS_sana = zeros(N_sens, N_freq);

for i = 1:N_sens
    for j = 1:N_sens
        S_sana(i,j,:) = cpsd(ysana(:,i), ysana(:,j), window, noverlap, nfft, fssana);
    end
end

for k = 1:N_freq
    [U, Sigma, ~] = svd(S_sana(:,:,k));
    SV1_sana(k) = Sigma(1,1);
    MS_sana(:,k) = U(:,1);
end

SV1_sana_dB = 10*log10(SV1_sana);

[pks_sana, locs_sana] = findpeaks(SV1_sana_dB, f_sana,...
    'MinPeakProminence',5,'MinPeakDistance',12);

% Plot FDD sana

figure();

hold on
grid on

plot(f_sana, SV1_sana, '-','LineWidth',1.2,'Color',c_sana);

for k = 1:length(locs_sana)

    sv_lin = 10^(pks_sana(k)/10);

    plot(locs_sana(k), sv_lin, 'o','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor',c_sana);
end

for j = 1:length(mark_x_sana)

    [~, kk] = min(abs(f_sana - mark_x_sana(j)));

    plot(f_sana(kk), SV1_sana(kk), 'x','MarkerSize',12,'LineWidth',2.5,'Color','k');
end

set(gca,'YScale','log')

title('FDD Healthy')
xlabel('Frequency [Hz]')
ylabel('SV_1')

xlim([0 fssana/2])

hold off

%% FDD - Danno 1

[~, f_d1] = cpsd(yd1(:,1), yd1(:,1), window, noverlap, nfft, fsd1);
N_freq1 = length(f_d1);

S_d1 = zeros(N_sens, N_sens, N_freq1);
SV1_d1 = zeros(N_freq1,1);
MS_d1 = zeros(N_sens, N_freq1);

for i = 1:N_sens
    for j = 1:N_sens
        S_d1(i,j,:) = cpsd(yd1(:,i), yd1(:,j), window, noverlap, nfft, fsd1);
    end
end

for k = 1:N_freq1
    [U, Sigma, ~] = svd(S_d1(:,:,k));
    SV1_d1(k) = Sigma(1,1);
    MS_d1(:,k) = U(:,1);
end

SV1_d1_dB = 10*log10(SV1_d1);

[pks_d1, locs_d1] = findpeaks(SV1_d1_dB, f_d1,...
    'MinPeakProminence',5,'MinPeakDistance',12);
pks_d1(6,1)=-74.7309;
locs_d1(6,1)=158;

figure();

hold on
grid on

plot(f_d1, SV1_d1, '-','LineWidth',1.2,'Color',c_d1);

for k = 1:length(locs_d1)

    sv_lin = 10^(pks_d1(k)/10);

    plot(locs_d1(k), sv_lin, 's','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor',c_d1);
end

set(gca,'YScale','log')

title('FDD Damage 1')
xlabel('Frequency [Hz]')
ylabel('SV_1')

xlim([0 fsd1/2])

hold off

%% FDD - Danno 2

[~, f_d2] = cpsd(yd2(:,1), yd2(:,1), window, noverlap, nfft, fsd2);
N_freq2 = length(f_d2);

S_d2 = zeros(N_sens, N_sens, N_freq2);
SV1_d2 = zeros(N_freq2,1);
MS_d2 = zeros(N_sens, N_freq2);

for i = 1:N_sens
    for j = 1:N_sens
        S_d2(i,j,:) = cpsd(yd2(:,i), yd2(:,j), window, noverlap, nfft, fsd2);
    end
end

for k = 1:N_freq2
    [U, Sigma, ~] = svd(S_d2(:,:,k));
    SV1_d2(k) = Sigma(1,1);
    MS_d2(:,k) = U(:,1);
end

SV1_d2_dB = 10*log10(SV1_d2);

[pks_d2, locs_d2] = findpeaks(SV1_d2_dB, f_d2,...
    'MinPeakProminence',5,'MinPeakDistance',11);
pks_d2(2,1)=-59.2275;
locs_d2(2,1)=30.5;

figure();

hold on
grid on

plot(f_d2, SV1_d2, '-','LineWidth',1.2,'Color',c_d2);

for k = 1:length(locs_d2)

    sv_lin = 10^(pks_d2(k)/10);

    plot(locs_d2(k), sv_lin, '^','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor',c_d2);
end

set(gca,'YScale','log')

title('FDD Damage 2')
xlabel('Frequency [Hz]')
ylabel('SV_1')

xlim([0 fsd2/2])

hold off

%% Mode Shapes - Sana

idx_sana = zeros(length(locs_sana),1);

for i = 1:length(locs_sana)
    [~, idx_sana(i)] = min(abs(f_sana - locs_sana(i)));
end

phi_sana = real(MS_sana(:, idx_sana));


for i = 1:size(phi_sana,2)
    phi_sana(:,i) = phi_sana(:,i) / max(abs(phi_sana(:,i)));

    if phi_sana(1,i) < 0
        phi_sana(:,i) = -phi_sana(:,i);
    end
end

%% Mode Shapes - Danno 1

idx_d1 = zeros(length(locs_d1),1);

for i = 1:length(locs_d1)
    [~, idx_d1(i)] = min(abs(f_d1 - locs_d1(i)));
end

phi_d1 = real(MS_d1(:, idx_d1));


for i = 1:size(phi_d1,2)
    phi_d1(:,i) = phi_d1(:,i) / max(abs(phi_d1(:,i)));

    if phi_d1(1,i) < 0
        phi_d1(:,i) = -phi_d1(:,i);
    end
end

%% Mode Shapes - Danno 2

idx_d2 = zeros(length(locs_d2),1);

for i = 1:length(locs_d2)
    [~, idx_d2(i)] = min(abs(f_d2 - locs_d2(i)));
end

phi_d2 = real(MS_d2(:, idx_d2));


for i = 1:size(phi_d2,2)
    phi_d2(:,i) = phi_d2(:,i) / max(abs(phi_d2(:,i)));

    if phi_d2(1,i) < 0
        phi_d2(:,i) = -phi_d2(:,i);
    end
end

% PLOT MODE SHAPES - Healthy vs Damage 1


x_sens = [0.05 0.9 0.33 0.5];
vect_x = 0:0.001:1;

c_d1  = [0.466 0.674 0.188];
c_d2  = [0.85  0     0];
c_ref = [0.55 0.55 0.55];

n_modes = 6;

figure();

for k = 1:n_modes

    subplot(2,3,k)

    hold on
    grid on

    % Theoretical sinusoidal mode
    sin_full = sin(k*pi*vect_x);

    sin_sens = sin(k*pi*x_sens);

    scale_ref = 1/norm(sin_sens);

    sin_full = sin_full;
    sin_sens = sin_sens;

    % Sign alignment with healthy
    if sin_sens * phi_sana(:,k) < 0
        sin_full = -sin_full;
    end

    % Grey reference curve
    plot(vect_x, sin_full, '-','LineWidth',1.5,'Color',c_ref);

    % Beam ends
    plot([0 1],[0 0],'k.','MarkerSize',12);

    % Damage 1 markers
    plot(x_sens, phi_d1(:,k), 's','Color',c_d1,'MarkerFaceColor',c_d1,'MarkerSize',9,'LineStyle','none');

    title(['Mode ', num2str(k)])

    xlabel('x/L [-]')
    ylabel('\phi [-]')

    ylim([-1 1])
    xlim([0 1])

    hold off
end

sgtitle('Mode shapes - Damage 1')

% PLOT MODE SHAPES - Healthy

figure();

for k = 1:n_modes

    subplot(2,3,k)

    hold on
    grid on

    % Theoretical sinusoidal mode
    sin_full = sin(k*pi*vect_x);
    sin_sens = sin(k*pi*x_sens);

    % Sign alignment with identified mode
    if sin_sens * phi_sana(:,k) < 0
        sin_full = -sin_full;
    end

    % Reference curve
    plot(vect_x, sin_full, '-', ...
        'LineWidth',1.5, ...
        'Color',c_ref);

    % Beam ends
    plot([0 1],[0 0], ...
        'k.', ...
        'MarkerSize',12);

    % Healthy mode shape
    plot(x_sens, phi_sana(:,k), ...
        'o', ...
        'Color',c_sana, ...
        'MarkerFaceColor',c_sana, ...
        'MarkerSize',9, ...
        'LineStyle','none');

    title(['Mode ' num2str(k)])

    xlabel('x/L [-]')
    ylabel('\phi [-]')

    ylim([-1 1])
    xlim([0 1])

    hold off

end

sgtitle('Mode shapes - Healthy')

% PLOT MODE SHAPES - Healthy vs Damage 2


figure();

for k = 1:n_modes

    subplot(2,3,k)

    hold on
    grid on

    % Theoretical sinusoidal mode
    sin_full = sin(k*pi*vect_x);

    sin_sens = sin(k*pi*x_sens);

    scale_ref = 1/norm(sin_sens);

    sin_full = sin_full;
    sin_sens = sin_sens;

    % Sign alignment with healthy
    if sin_sens * phi_sana(:,k) < 0
        sin_full = -sin_full;
    end

    % Grey reference curve
    plot(vect_x, sin_full, '-', ...
        'LineWidth',1.5, ...
        'Color',c_ref);

    % Beam ends
    plot([0 1],[0 0],'k.','MarkerSize',12);

    % Damage 2 markers
    plot(x_sens, phi_d2(:,k), '^','Color',c_d2,'MarkerFaceColor',c_d2,'MarkerSize',9,'LineStyle','none');

    title(['Mode ' num2str(k)])

    xlabel('x/L [-]')
    ylabel('\phi [-]')

    ylim([-1 1])
    xlim([0 1])

    hold off
end

sgtitle('Mode shapes - Damage 2')


%% MAC

% Parameters for MAC-at-peaks plots

band_wide = 12;          % Hz
peak_prom_search = 1.5;

c_sana = [0     0.447 0.741];
c_d1   = [0.466 0.674 0.188];
c_d2   = [0.85  0     0];
c_best = [1.00  0.85  0.00];

n_modes = 6;

MAC_diag_d1 = zeros(n_modes,1);
MAC_diag_d2 = zeros(n_modes,1);

for i = 1:n_modes

    % Healthy vs Damage 1
    num1 = abs(phi_sana(:,i)' * phi_d1(:,i))^2;

    den1 = (phi_sana(:,i)' * phi_sana(:,i)) * ...
           (phi_d1(:,i)'   * phi_d1(:,i));

    MAC_diag_d1(i) = num1 / den1;

    % Healthy vs Damage 2
    num2 = abs(phi_sana(:,i)' * phi_d2(:,i))^2;

    den2 = (phi_sana(:,i)' * phi_sana(:,i)) * ...
           (phi_d2(:,i)'   * phi_d2(:,i));

    MAC_diag_d2(i) = num2 / den2;

    % Damage 1 vs Damage 2
    num3 = abs(phi_d1(:,i)' * phi_d2(:,i))^2;

    den3 = (phi_d1(:,i)' * phi_d1(:,i)) * ...
           (phi_d2(:,i)'   * phi_d2(:,i));

    MAC_diag_d3(i) = num3 / den3;

end

fprintf('\nMAC Healthy vs Damage 1\n')

for i = 1:n_modes
    fprintf('Mode %d : %.5f\n', i, MAC_diag_d1(i));
end

fprintf('\nMAC Healthy vs Damage 2\n')

for i = 1:n_modes
    fprintf('Mode %d : %.5f\n', i, MAC_diag_d2(i));
end

fprintf('\nMAC Damage 1 vs Damage 2\n')

for i = 1:n_modes
    fprintf('Mode %d : %.5f\n', i, MAC_diag_d3(i));
end


% FIGURE MAC at peaks - Damage 1

figure();

for k = 1:n_modes

    f_center = locs_sana(k);
    % Default bandwidth
    f_lo = f_center - band_wide;
    f_hi = f_center + band_wide;
    % Custom bandwidths
    if k == 5
        % Mode 5
        f_hi = 145;
    elseif k == 6
        % Mode 6
        f_lo = 135;
        f_hi = 205;
    end

    band_mask = f_d1 >= f_lo & f_d1 <= f_hi;

    f_band  = f_d1(band_mask);
    sv_band = SV1_d1_dB(band_mask);

    [pks_b, idx_in_band] = findpeaks(sv_band,'MinPeakProminence',peak_prom_search);

    if isempty(pks_b)

        [pks_b, idx_in_band] = max(sv_band);

    end

    f_peaks = f_band(idx_in_band);

    n_pks = length(f_peaks);

    mac_vals = zeros(n_pks,1);

    for ii = 1:n_pks

        [~, kk] = min(abs(f_d1 - f_peaks(ii)));

        u_t = real(MS_d1(:,kk));

        u_s = phi_sana(:,k);

        mac_vals(ii) = abs(u_s' * u_t)^2 / ...
            ((u_s' * u_s) * (u_t' * u_t));

    end

    [mac_best, idx_best] = max(mac_vals);

    f_best = f_peaks(idx_best);

    %% TOP

    subplot(2,n_modes,k)

    hold on
    grid on

    plot(f_peaks, mac_vals, 'o','MarkerSize',7,'MarkerEdgeColor','k','MarkerFaceColor',c_d1);

    plot(f_best, mac_best, 'o','MarkerSize',10,'MarkerEdgeColor','k','MarkerFaceColor',c_best,'LineWidth',1.2);

    xline(f_center,'--','Color',c_sana,'LineWidth',1);

    xlim([f_lo f_hi])
    ylim([0 1.05])

    title(['Mode ' num2str(k)])

    if k == 1
        ylabel('MAC')
    end

    text(f_best, mac_best-0.07,sprintf('%.5f', mac_best),'HorizontalAlignment','center','FontSize',8,'FontWeight','bold','BackgroundColor','w');

    hold off

    %% BOTTOM

    subplot(2,n_modes,k+n_modes)

    hold on
    grid on

    plot(f_band, sv_band, '-','LineWidth',1.2,'Color',c_d1);

    plot(f_peaks, pks_b, 'o','MarkerSize',6,'MarkerEdgeColor','k','MarkerFaceColor',c_d1);

    plot(f_best, pks_b(idx_best), 'o','MarkerSize',10,'MarkerEdgeColor','k','MarkerFaceColor',c_best,'LineWidth',1.2);

    xline(f_center,'--','Color',c_sana,'LineWidth',1);

    xlim([f_lo f_hi])

    xlabel('Frequency [Hz]')

    if k == 1
        ylabel('SV_1[dB]')
    end

    text(f_best, pks_b(idx_best)+2,sprintf('%.2f Hz', f_best),'HorizontalAlignment','center','FontSize',8,'FontWeight','bold','BackgroundColor','w');

    hold off

end

sgtitle('MAC-Damage 1')

% FIGURE MAC at peaks - Damage 2

figure();

for k = 1:n_modes

    f_center = locs_sana(k);

    f_lo = f_center - band_wide;
    f_hi = f_center + band_wide;

    band_mask = f_d2 >= f_lo & f_d2 <= f_hi;

    f_band  = f_d2(band_mask);
    sv_band = SV1_d2_dB(band_mask);

    [pks_b, idx_in_band] = findpeaks(sv_band,'MinPeakProminence',peak_prom_search);

    if isempty(pks_b)

        [pks_b, idx_in_band] = max(sv_band);

    end

    f_peaks = f_band(idx_in_band);

    n_pks = length(f_peaks);

    mac_vals = zeros(n_pks,1);

    for ii = 1:n_pks

        [~, kk] = min(abs(f_d2 - f_peaks(ii)));

        u_t = real(MS_d2(:,kk));

        u_s = phi_sana(:,k);

        mac_vals(ii) = abs(u_s' * u_t)^2 / ...
            ((u_s' * u_s) * (u_t' * u_t));

    end

    [mac_best, idx_best] = max(mac_vals);

    f_best = f_peaks(idx_best);

    %% TOP

    subplot(2,n_modes,k)

    hold on
    grid on

    plot(f_peaks, mac_vals, '^','MarkerSize',7,'MarkerEdgeColor','k','MarkerFaceColor',c_d2);

    plot(f_best, mac_best, 'o','MarkerSize',10,'MarkerEdgeColor','k','MarkerFaceColor',c_best,'LineWidth',1.2);

    xline(f_center,'--','Color',c_sana,'LineWidth',1);

    xlim([f_lo f_hi])
    ylim([0 1.05])

    title(['Mode ' num2str(k)])

    if k == 1
    ylabel('MAC')
    end

text(f_best, mac_best-0.07,sprintf('%.5f', mac_best),'HorizontalAlignment','center','FontSize',8,'FontWeight','bold','BackgroundColor','w');

hold off

    hold off

    %% BOTTOM

    subplot(2,n_modes,k+n_modes)

    hold on
    grid on

    plot(f_band, sv_band, '-','LineWidth',1.2,'Color',c_d2);

    plot(f_peaks, pks_b, '^','MarkerSize',6,'MarkerEdgeColor','k','MarkerFaceColor',c_d2);

    plot(f_best, pks_b(idx_best), 'o','MarkerSize',10,'MarkerEdgeColor','k','MarkerFaceColor',c_best,'LineWidth',1.2);

    xline(f_center,'--','Color',c_sana,'LineWidth',1);

    xlim([f_lo f_hi])

    xlabel('Frequency [Hz]')

    if k == 1
    ylabel('SV_1[dB]')
    end

text(f_best, pks_b(idx_best)+2,sprintf('%.2f Hz', f_best),'HorizontalAlignment','center','FontSize',8,'FontWeight','bold','BackgroundColor','w');

hold off

    hold off

end

sgtitle('MAC-Damage 2')

% FIGURE MAC of modes

figure();

hold on
grid on

h_d1 = plot(locs_d1(1:n_modes), MAC_diag_d1,'s','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor',c_d1,'LineStyle','none');

h_d2 = plot(locs_d2(1:n_modes), MAC_diag_d2,'^','MarkerSize',8,'MarkerEdgeColor','k','MarkerFaceColor',c_d2,'LineStyle','none');


all_vals = [MAC_diag_d1(:); MAC_diag_d2(:); MAC_diag_d3(:)];

y_min = min(all_vals) - ...
    0.15*(1-min(all_vals)) - 0.001;

ylim([y_min 1.002])

yline(1,':k','MAC = 1')

xlabel('frequency [Hz]')

ylabel('MAC')

title('MAC of modes')

legend([h_d1 h_d2],{'Healthy vs Damage 1','Healthy vs Damage 2','Damage 1 vs Damage 2'},'Location','southeast')

hold off