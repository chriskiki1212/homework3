clear; clc;
% y 往上  x 往前  z往右
%% ===== 參數設定 =====
Fs = 50;              % 取樣頻率 (Hz)
g = 9.80665;
S = [0.999636 0.999135 1.202699];   % 比例校正
B = [0.014909 -0.000842 -0.221706]; % 偏移校正 m/s^2

%% ===== 選檔 =====
[ftxt,ptxt] = uigetfile({'*.txt'}, '選擇 nRF Connect 動態 .txt 檔');
if isequal(ftxt,0), error('未選 TXT 檔'); end
txtPath = fullfile(ptxt, ftxt);

%% ===== 讀取 TXT → Nx6（acc_x acc_y acc_z gyro_x gyro_y gyro_z） =====
Raw = load_imu_txt_nrf_log(txtPath);
fprintf('已讀 %s → 尺寸 %s\n', ftxt, mat2str(size(Raw)));

acc = Raw(:,1:3)/16384;
gyro = Raw(:,4:6)/131;

accc = acc;
accc = accc*g;
acccx = accc(:,1);
acccy = accc(:,2);
acccz = accc(:,3);

acc = acc .* S + B;
acc = acc*g;
accx = acc(:,1);
accy = acc(:,2);
accz = acc(:,3);
gz   = gyro(:,3);


figure('Name','calibration前後x加速度-時間','NumberTitle','off')
t = (0:length(acccx)-1) / Fs; 
plot(t, acccx, 'b','DisplayName', 'calibration 前'); hold on;
plot(t, accx, 'r', 'LineWidth', 1.5, 'DisplayName', 'calibration 後');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('calibration前後加速度-時間');
legend;
grid on;

figure('Name','calibration前後y加速度-時間','NumberTitle','off')
t = (0:length(acccy)-1) / Fs; 
plot(t, acccy, 'b','DisplayName', 'calibration 前'); hold on;
plot(t, accy, 'r', 'LineWidth', 1.5, 'DisplayName', 'calibration 後');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('calibration前後加速度-時間');
legend;
grid on;

figure('Name','calibration前後z加速度-時間','NumberTitle','off')
t = (0:length(acccz)-1) / Fs; 
plot(t, acccz, 'b','DisplayName', 'calibration 前'); hold on;
plot(t, accz, 'r', 'LineWidth', 1.5, 'DisplayName', 'calibration 後');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('calibration前後加速度-時間');
legend;
grid on;

acccx = accx;
acccy = accy;
acccz = accz;


%% ===== 大地座標轉換 (RPY互補濾波) =====
mag = zeros(size(acc));  % 沒有磁力計
orientation = zeros(length(Raw),4); 

alphaCF = 0.98;  
dt = 1 / Fs;
N = size(acc,1);

roll  = atan2(acc(:,2), acc(:,3));
pitch = atan2(-acc(:,1), sqrt(acc(:,2).^2 + acc(:,3).^2));
yaw   = zeros(N,1);
eulRPY = zeros(N,3);
eulRPY(1,:) = [roll(1) pitch(1) yaw(1)];

Gdps2 = deg2rad(gyro);

for k = 2:N
    roll_g  = eulRPY(k-1,1) + Gdps2(k,1)*dt;
    pitch_g = eulRPY(k-1,2) + Gdps2(k,2)*dt;
    yaw_g   = eulRPY(k-1,3) + Gdps2(k,3)*dt;

    roll_a  = atan2(acc(k,2), acc(k,3));
    pitch_a = atan2(-acc(k,1), sqrt(acc(k,2)^2 + acc(k,3)^2));

    roll  = alphaCF*roll_g  + (1-alphaCF)*roll_a;
    pitch = alphaCF*pitch_g + (1-alphaCF)*pitch_a;
    yaw   = yaw_g;

    eulRPY(k,:) = [roll pitch yaw];
end

a_earth = zeros(size(acc));
for k = 1:N
    R = eul2rotm_ZYX(eulRPY(k,:));
    a_earth(k,:) = (R * acc(k,:)')';
    a_earth(k,3) = a_earth(k,3) - 9.81;
end

accx = a_earth(:,1);
accy = a_earth(:,2);
accz = a_earth(:,3);





figure('Name','轉大地座標前後x加速度-時間','NumberTitle','off')
t = (0:length(acccx)-1) / Fs; 
plot(t, acccx, 'b','DisplayName', '轉大地座標 前'); hold on;
plot(t, accx, 'r', 'LineWidth', 1.5, 'DisplayName', '轉大地座標 後');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('轉大地座標前後加速度-時間');
legend;
grid on;

figure('Name','轉大地座標前後y加速度-時間','NumberTitle','off')
t = (0:length(acccy)-1) / Fs; 
plot(t, acccy, 'b','DisplayName', '轉大地座標 前'); hold on;
plot(t, accy, 'r', 'LineWidth', 1.5, 'DisplayName', '轉大地座標 後');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('轉大地座標前後加速度-時間');
legend;
grid on;

figure('Name','轉大地座標前後z加速度-時間','NumberTitle','off')
t = (0:length(acccz)-1) / Fs; 
plot(t, acccz, 'b','DisplayName', '轉大地座標 前'); hold on;
plot(t, accz, 'r', 'LineWidth', 1.5, 'DisplayName', '轉大地座標 後');
xlabel('Time (s)');
ylabel('Acceleration (m/s^2)');
title('轉大地座標前後加速度-時間');
legend;
grid on;





%% ===== 大地訊號濾波 =====
Fc = 1;
[b,a] = butter(2, Fc/(Fs/2), 'low');
accx = filtfilt(b,a,accx);
accy = filtfilt(b,a,accy);
accz = filtfilt(b,a,accz);

Fc = 2;
[b,a] = butter(2, Fc/(Fs/2), 'low');
gz = filtfilt(b,a,gz);

%% ===== 找角速度峰值 =====
min_distance = 40;

[all_peak_vals, all_peak_idx] = findpeaks(gz,'MinPeakDistance',min_distance);
idx_first_max  = all_peak_vals > 60;
idx_second_max = all_peak_vals < -3;
peak_values_max1 = all_peak_vals(idx_first_max);
peak_indices_max1 = all_peak_idx(idx_first_max);
peak_values_max2 = all_peak_vals(idx_second_max);
peak_indices_max2 = all_peak_idx(idx_second_max);

[all_min_vals, all_min_idx] = findpeaks(-gz,'MinPeakDistance',min_distance);
all_min_vals = -all_min_vals;
idx_first_min  = all_min_vals < -35;
idx_second_min = all_min_vals >= -35 & all_min_vals <= -10;
peak_values_min1 = all_min_vals(idx_first_min);
peak_indices_min1 = all_min_idx(idx_first_min);
peak_values_min2 = all_min_vals(idx_second_min);
peak_indices_min2 = all_min_idx(idx_second_min);

%% ===== 合併極值判斷 stage =====
all_peaks_idx = sort([peak_indices_min1; peak_indices_max1; peak_indices_min2; peak_indices_max2]);
stage = zeros(size(gz));

for i = 1:length(all_peaks_idx)
    idx = all_peaks_idx(i);
    if ismember(idx, peak_indices_min1), stage_type=0;
    elseif ismember(idx, peak_indices_max1), stage_type=1;
    elseif ismember(idx, peak_indices_min2), stage_type=2;
    elseif ismember(idx, peak_indices_max2), stage_type=3;
    end
    
    if i < length(all_peaks_idx), next_idx = all_peaks_idx(i+1)-1;
    else next_idx = length(gz); end
    
    stage(idx:next_idx) = stage_type;
end

%% ===== 截斷訊號 =====
last_idx  = max([peak_indices_max1(end), peak_indices_min1(end), peak_indices_min2(end), peak_indices_max2(end)]);
first_idx = peak_indices_min1(1);

accx_trunc = accx(first_idx:last_idx);
accy_trunc = accy(first_idx:last_idx);
accz_trunc = accz(first_idx:last_idx);
stage_trunc = stage(first_idx:last_idx);
N_trunc = length(accx_trunc);

%% ===== 積分成速度 + 位移 (三軸) =====
vx = zeros(N_trunc,1); vy = zeros(N_trunc,1); vz = zeros(N_trunc,1);
x  = zeros(N_trunc,1); y  = zeros(N_trunc,1); z  = zeros(N_trunc,1);

for n = 2:N_trunc
    vx(n) = vx(n-1) + accx_trunc(n)*dt;
    vy(n) = vy(n-1) + accy_trunc(n)*dt;
    vz(n) = vz(n-1) + accz_trunc(n)*dt;
    
    if stage_trunc(n)==0 && stage_trunc(n-1)~=0
        vx(n)=0; vy(n)=0; vz(n)=0;
    end
end

%% ===== 找每段 stage=0 起點 =====
zero_idx = peak_indices_min1 - peak_indices_min1(1) + 1;

% y方向線性校正
vy_corr = vy;
for k=1:length(zero_idx)-1
    s = zero_idx(k); e = zero_idx(k+1)-1;
    drift = linspace(vy_corr(s), vy_corr(e), e-s+1)';
    vy_corr(s:e) = vy_corr(s:e) - (drift - drift(1));
end
vy = vy_corr;

% z方向線性校正
vz_corr = vz;
for k=1:length(zero_idx)-1
    s = zero_idx(k); e = zero_idx(k+1)-1;
    drift = linspace(vz_corr(s), vz_corr(e), e-s+1)';
    vz_corr(s:e) = vz_corr(s:e) - (drift - drift(1));
end
vz = vz_corr;

% x方向線性校正
vx_corr = vx;
for k=1:length(zero_idx)-1
    s = zero_idx(k); e = zero_idx(k+1)-1;
    drift = linspace(vx_corr(s), vx_corr(e), e-s+1)';
    vx_corr(s:e) = vx_corr(s:e) - (drift - drift(1));
end
vx = vx_corr;

%% ===== 平均值校正 =====
p2 = peak_indices_max1 - peak_indices_min1(1) + 1;
p2 = p2(2:end);

vx = vx - mean(vx(p2));
vy = vy;
vz = vz - mean(vz(p2));

%% ===== 積分成位移 =====
for n = 2:N_trunc
    x(n) = x(n-1) + vx(n)*dt;
    y(n) = y(n-1) + vy(n)*dt;
    z(n) = z(n-1) + vz(n)*dt;
end

% y方向每步段線性校正 (頭尾都為0)
y_corr = y;
for k = 1:length(zero_idx)-1
    s = zero_idx(k); 
    e = zero_idx(k+1)-1;
    % 建立線性曲線，起點 y_corr(s)=0，結尾 y_corr(e)=0
    drift = linspace(y_corr(s), y_corr(e), e-s+1)';  % 原始線性漂移
    y_corr(s:e) = y_corr(s:e) - linspace(y_corr(s), y_corr(e), e-s+1)';
    % 簡單方法：直接線性插值從0到0
    %y_corr(s:e) = y_corr(s:e) - drift + linspace(0,0,e-s+1)'; 
end
% 處理最後一段 (從最後一個 zero_idx 到 y 結尾)
s = zero_idx(end);
e = length(y);
y_corr(s:e) = y_corr(s:e) - linspace(y_corr(s), y_corr(e), e-s+1)';
y = y_corr;
y = y -mean(y);

%% ===== 畫圖檢查 =====
figure('Name','三軸位移','NumberTitle','off')
subplot(3,1,1); plot(x); ylabel('X (m)'); title('X位移');
subplot(3,1,2); plot(y); ylabel('Y (m)'); title('Y位移 (垂直, 歸零校正)');
subplot(3,1,3); plot(z); ylabel('Z (m)'); xlabel('樣本點'); title('Z位移');

%% ===== 畫 accx、vx、stage =====
figure('Name','accx、vx 與 stage','NumberTitle','off')
yyaxis left
plot(accx_trunc,'k','LineWidth',1.2); hold on;
plot(vx,'r','LineWidth',1.2);
ylabel('accx / vx');
xlabel('樣本點'); title('X方向訊號與Stage'); grid on;
yyaxis right
stairs(stage_trunc,'b','LineWidth',1.5);
ylabel('Stage'); ylim([-0.5 3.5]); yticks(0:3);

%% ===== 步數與步長 =====


% 記錄每個步段的最大 y 位移
max_y_each_step = zeros(length(zero_idx)-1,1);

for k = 1:length(zero_idx)-1
    s = zero_idx(k);
    e = zero_idx(k+1)-1;
    max_y_each_step(k) = max(y(s:e));
end

% 計算平均最大值

avg_max_y = mean(max_y_each_step);
step_height = avg_max_y;
step_num = length(peak_values_max1);
step_length = x(end)/step_num/2;
step_period = (last_idx-first_idx)/Fs/step_num;
totlength = x(end);
step_v = totlength / ((last_idx-first_idx)/Fs);
fprintf('步速: %.3f m/s,步高: %.3f m,步數: %d, 步長: %.3f m, 週期: %.3f s, 總位移: %.3f m\n', ...
  step_v,  step_height, step_num, step_length, step_period, totlength);




figure('Name','3D 位移路線圖','NumberTitle','off')
plot3(x, y, z, 'LineWidth', 1.5);   % 畫3D曲線
grid on;
xlabel('X 位移 (m)');
ylabel('Y 位移 (m)');
zlabel('Z 位移 (m)');
title('三軸位移 3D 路線圖');
axis equal;   % 保持各軸比例
view(45,30);  % 設定視角 (方位角 45°, 仰角 30°)


%% ===== 讀檔 & RPY & 旋轉矩陣 函式 =====
function M = load_imu_txt_nrf_log(path)
    txt = fileread(path); lines = splitlines(string(txt));
    lines = strip(lines); lines = lines(lines~="");
    pat = '([0-9A-Fa-f]{2}(?:-[0-9A-Fa-f]{2}){19,})';
    seq = strings(0,1);
    for k=1:numel(lines)
        tok = regexp(lines(k), pat, 'tokens');
        if ~isempty(tok)
            lens = cellfun(@(t) numel(split(t{1},'-')), tok);
            [~,idx] = max(lens); seq(end+1,1)=string(tok{idx}{1});
        end
    end
    if isempty(seq), error('沒有偵測到十六進位封包'); end
    n=numel(seq); data=zeros(n,6); keep=false(n,1);
    for k=1:n
        bytes = split(seq(k),'-'); if numel(bytes)<16, continue; end
        mid = bytes(5:16); vals=zeros(1,6);
        for i=1:6
            lo=hex2dec(mid{2*i-1}); hi=hex2dec(mid{2*i});
            v = bitor(lo, bitshift(hi,8)); if v>=2^15, v=v-2^16; end
            vals(i)=v;
        end
        data(k,:)=vals; keep(k)=true;
    end
    M = data(keep,:);
end

function R = eul2rotm_ZYX(rpy)
    cx=cos(rpy(1)); sx=sin(rpy(1)); cy=cos(rpy(2)); sy=sin(rpy(2)); cz=cos(rpy(3)); sz=sin(rpy(3));
    Rz=[cz -sz 0; sz cz 0; 0 0 1]; Ry=[cy 0 sy; 0 1 0; -sy 0 cy]; Rx=[1 0 0; 0 cx -sx; 0 sx cx];
    R = Rz*Ry*Rx;
end
