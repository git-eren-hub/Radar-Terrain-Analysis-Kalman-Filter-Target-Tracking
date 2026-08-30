function dted2_enu_kf_main()
    dt2File = 'N36.dt2';
    radar_rc = [1801, 1801];  % radar location
    r0c0 = [1401, 1401];      % initial location 
    r1c1 = [2201, 2201];      % last location
    T = 500;                  % sample number
    dt = 0.1;                 % sample period (s)
    height_offset_m = 10;

    use_measurement_noise = true;
    meas_noise_std = [2; 2; 1]*10;
    process_accel_std = 0.5;
    rms_threshold = 10;

    [Z, latVec, lonVec, swLatDeg_hdr, swLonDeg_hdr, ~, ~] = read_dted2_from_header(dt2File);

    fprintf('Header SW (deg): (%.6f, %.6f)\n', swLatDeg_hdr, swLonDeg_hdr);
    fprintf('Grid NW (deg): (%.6f, %.6f)\n', latVec(1), lonVec(1));
    fprintf('Grid SE (deg): (%.6f, %.6f)\n', latVec(end), lonVec(end));

    if ~(latVec(1) > latVec(end) && lonVec(1) < lonVec(end))
        error('Orientation not North->South / West->East as required.');
    end

    radar_lat = latVec(radar_rc(1));  % deg
    radar_lon = lonVec(radar_rc(2));  % deg
    radar_h = double(Z(radar_rc(1), radar_rc(2)));  % m

    [a, e2] = wgs84();
    [XR, YR, ZR] = geodetic2ecef(radar_lat, radar_lon, radar_h, a, e2);
    R_ecef2enu = ecef2enu_rotation(radar_lat, radar_lon);  % ECEF -> ENU

    rows = linspace(r0c0(1), r1c1(1), T);
    cols = linspace(r0c0(2), r1c1(2), T);

    obj_lat = interp1(1:numel(latVec), latVec, rows, 'linear');     % deg
    obj_lon = interp1(1:numel(lonVec), lonVec, cols, 'linear');     % deg

    Z_dbl = double(Z);
    obj_ground = interp2(1:numel(lonVec), 1:numel(latVec), Z_dbl, cols, rows, 'linear');
    obj_h = obj_ground + height_offset_m;  % m

    % Force row vectors (1xT) and derive again
    obj_lat = obj_lat(:)';
    obj_lon = obj_lon(:)';
    obj_h = obj_h(:)';
    T = numel(obj_lat);


    [XO, YO, ZO] = geodetic2ecef(obj_lat, obj_lon, obj_h, a, e2);  % Geodetic -> ECEF -> ENU (relative to radar)
    XO = XO(:)'; YO = YO(:)'; ZO = ZO(:)';        % 1xT row vectors
    obj_ecef = [XO - XR; YO - YR; ZO - ZR];       % 3xT
    obj_enu_true = R_ecef2enu * obj_ecef;        % 3xT (x=E, y=N, z=U)

    % Measurement Noise
    rng(1);
    noise = repmat(meas_noise_std, 1, T) .* randn(3, T);
    z_meas = obj_enu_true + (use_measurement_noise * noise);
    
    % Kalman Filter
    A = [eye(3), dt*eye(3); zeros(3), eye(3)]; % state transition
    H = [eye(3), zeros(3)];                    % measurement model
    G = [0.5*dt^2*eye(3); dt*eye(3)];          % process noise input (how acceleration perturbs state)
    Q = (process_accel_std^2) * (G*G.');  % process noise covariance (how much model bends)
    R = diag((use_measurement_noise * meas_noise_std + ~use_measurement_noise*1e-4).^2); % measurement noise covariance (how noisy the ENU sensor is)

    
    xk = [z_meas(:,1); zeros(3,1)];       % initial states / [x y z vx vy vz]
    Pk = blkdiag(100*eye(3), 10*eye(3));  % initial state covariance (uncertainty)
    xhat = zeros(6, T);
    for k = 1:T
        xk = A*xk;   % new state from old state and state transition
        Pk = A*Pk*A' + Q; 

        zk = z_meas(:,k);
        Sk = H*Pk*H' + R;          % innovation covariance
        Kk = Pk*H'/Sk;             % Kalman Gain
        xk = xk + Kk*(zk - H*xk);  % state correction by residual (how far the prediction from the measurement)
        Pk = (eye(6) - Kk*H)*Pk;   % Covariance shrink (shrink the uncertainty, pull prediction toward the measurement)

        xhat(:,k) = xk;            % filtered states
    end
    est_enu = xhat(1:3,:);

    % Back to Geodetic for Output
    est_ecef = (R_ecef2enu') * est_enu + [XR; YR; ZR];
    [est_lat, est_lon, est_h] = ecef2geodetic(est_ecef(1,:), est_ecef(2,:), est_ecef(3,:), a, e2);
    
    delta = est_h - obj_ground;
    valid = ~isnan(delta);
    
    err = est_h - obj_ground;
    rmse = sqrt(mean(err(valid).^2));
    bias = mean(err(valid));
    sigma = std(err(valid));
    mae = mean(abs(err(valid)));

    fprintf('\n== KF (MSL) vs DTED ground (MSL) ==\n');
    % fprintf('Estimated geoid offset N_hat = %.2f m\n', N_hat_const);
    fprintf('RMSE = %.3f m, Bias = %.3f m, Sigma = %.3f m, MAE = %.3f m\n', rmse, bias, sigma, mae);

    result = 'FLYING';
    if rmse <= rms_threshold
        result = 'ON GROUND';
    end
    fprintf('Result (threshold %1.f m): %s\n', rms_threshold, result);

    idx_head = 1 : min(5, T); idx_tail = max(1, T-4) : T;
    % OUTPUT as LAT - LON - ALTITUDE
    disp('OUTPUT as LAT - LON - ALTITUDE');
    disp('First 5 KF samples [lat deg, lon deg, h m]:');
    disp([est_lat(idx_head).', est_lon(idx_head).', est_h(idx_head).']);
    disp('Last 5 KF samples [lat deg, lon deg, h m]:');
    disp([est_lat(idx_tail).', est_lon(idx_tail).', est_h(idx_tail).']);
    disp('DTED + 10 vs KF altitude');
    disp([obj_h(idx_head).', est_h(idx_head).']);

    % OUTPUT as ENU (Relative to Radar)
    disp('OUTPUT as ENU (Relative to Radar)');
    disp('First 5 (KF): [t s, East m, North m, Up m]:');
    disp([((idx_head-1)*dt).', est_enu(1, idx_head).', est_enu(2, idx_head).', est_enu(3, idx_head).']);
    disp('Last 5 (KF): [t s, East m, North m, Up m]:');
    disp([((idx_tail-1)*dt).', est_enu(1, idx_tail).', est_enu(2, idx_tail).', est_enu(3, idx_tail).']);

    % Numerical Outputs
    k1 = 1;
    k2 = size(obj_enu_true, 2);

    H_radar = double(Z(radar_rc(1), radar_rc(2)));
    H_start = double(Z(r0c0(1), r0c0(2))) + 10;
    H_end = double(Z(r1c1(1), r1c1(2))) + 10;
    
    fprintf('\nEXPECTED Up vs actual Up (True ENU):\n');
    fprintf('Radar H: %.2f m\n', H_radar);
    fprintf('Start H: %.2f m -> expected Up ~ %.2f m\n', H_start, H_start - H_radar);
    fprintf('End H: %.2f m -> expected Up ~ %.2f m\n', H_end, H_end - H_radar);

    fprintf('\nTRUE ENU (object relative to radar):\n');
    fprintf('Start: E=%.2f m, N=%.2f m, U=%.2f m\n', obj_enu_true(1, k1), obj_enu_true(2, k1), obj_enu_true(3, k1));
    fprintf('End: E=%.2f m, N=%.2f m, U=%.2f m\n', obj_enu_true(1, k2), obj_enu_true(2, k2), obj_enu_true(3, k2));

    fprintf('\nKF minus True at END (should be small if noise small):\n');
    d_end = est_enu(:, k2) - obj_enu_true(:, k2);
    fprintf('dE = %.3f m, dN = %.3f m, dU = %.3f m\n', d_end(1), d_end(2), d_end(3));

    fprintf('\n+10 m check (object height minus terrain) at start/end:\n');
    obj_h_start = obj_h(k1);
    obj_h_end = obj_h(k2);
    fprintf('Start: %.2f m End: %.2f m (should both be ~10m above terrain at those pixels)\n', obj_h_start - double(Z(r0c0(1), r0c0(2))), obj_h_end - double(Z(r1c1(1), r1c1(2))));

    k = T;
    E = obj_enu_true(1, k); N = obj_enu_true(2, k); U = obj_enu_true(3, k);
    d = hypot(E, N);
    R = 6371000;

    E_s = smoothdata(z_meas(1,:), 'movmean', 5);
    N_s = smoothdata(z_meas(2,:), 'movmean', 5);
    U_s = smoothdata(z_meas(3,:), 'movmean', 5);
    v_meas_E = gradient(E_s, dt);
    v_meas_N = gradient(N_s, dt);
    v_meas_U = gradient(U_s, dt);
    % v_meas_E = [diff(E_s)/dt, NaN];
    % v_meas_N = [diff(N_s)/dt, NaN];
    % v_meas_U = [diff(U_s)/dt, NaN];

    H_radar = double(Z(radar_rc(1), radar_rc(2)));
    H_obj = obj_h(k);

    U_pred = (H_obj - H_radar) - d^2/(2*R);
    fprintf('U_meas = %.2f m, U_pred = %.2f m, diff = %.2f m\n', U, U_pred, U-U_pred);

    % PLOT
    figure;
    plot3(obj_enu_true(1,:), obj_enu_true(2,:), obj_enu_true(3,:), '.', 'DisplayName', 'True ENU'); hold on;
    plot3(z_meas(1,:), z_meas(2,:), z_meas(3,:), '.', 'DisplayName', 'Measured ENU');
    plot3(est_enu(1,:), est_enu(2,:), est_enu(3,:), '-', 'LineWidth', 1.5, 'DisplayName', 'KF ENU');
    grid on; xlabel('East (m)'); ylabel('North (m)'); zlabel('Up (m)');
    title('ENU Track (True / Measured / Kalman)');
    legend('Location', 'best');

    % PLOT with Elevations
    if ~exist('ds', 'var') || isempty(ds)
        target = 120;
        ds = max(1, round(max(size(Z)) / target));
    end

    lat_sub = latVec(1:ds:end);
    lon_sub = lonVec(1:ds:end);
    Z_sub = double(Z(1:ds:end, 1:ds:end));

    [LonGrid, LatGrid] = meshgrid(lon_sub, lat_sub);
    [Xg, Yg, Zg] = geodetic2ecef(LatGrid, LonGrid, Z_sub, a, e2);

    P = [(Xg(:) - XR)'; (Yg(:) - YR)'; (Zg(:) - ZR)'];
    EnuGrid = R_ecef2enu * P;
    EastGrid = reshape(EnuGrid(1,:), size(Xg));
    NorthGrid = reshape(EnuGrid(2,:), size(Xg));
    UpGrid = reshape(EnuGrid(3,:), size(Xg));

    figure;
    surf(EastGrid, NorthGrid, UpGrid, Z_sub, 'EdgeColor','none');
    hold on;
    plot3(obj_enu_true(1,:), obj_enu_true(2,:), obj_enu_true(3,:), 'k.', 'DisplayName', 'True ENU'); 
    plot3(z_meas(1,:), z_meas(2,:), z_meas(3,:), '.', 'DisplayName', 'Measured ENU');
    plot3(est_enu(1,:), est_enu(2,:), est_enu(3,:), '-', 'LineWidth', 1.5, 'DisplayName', 'KF ENU');

    alpha(0.85);
    colorbar;
    grid on; view(3);
    xlabel('East (m)'); ylabel('North (m)'); zlabel('Up (m)');
    title('Terrain (ENU) with True / Measured / KF Tracks');
    legend('Location', 'best');
end

function [Z, latVec, lonVec, swLatDeg, swLonDeg, dLatArcsec, dLonArcsec] = read_dted2_from_header(dt2File)

    fid = fopen(dt2File, 'r', 'ieee-be');
    assert(fid > 0, 'Cannot open file: %s', dt2File);

    uhl = fread(fid, 80, 'uint8=>char')';
    if ~contains(uhl, 'UHL')
        warning('UHL tag not found at start; attempting to continue anyway.');
    end

    tokLat = regexp(uhl, '(\d{2})(\d{2})(\d{2})([NS])', 'tokens', 'once');
    assert(~isempty(tokLat), 'Could not parse origin latitude from UHL.');
    swLatDeg = dms_to_deg(str2double(tokLat{1}), str2double(tokLat{2}), str2double(tokLat{3}), tokLat{4});

    tokLon = regexp(uhl, '(\d{3})(\d{2})(\d{2})([EW])', 'tokens', 'once');
    assert(~isempty(tokLon), 'Could not parse origin longitude from UHL.');
    swLonDeg = dms_to_deg(str2double(tokLon{1}), str2double(tokLon{2}), str2double(tokLon{3}), tokLon{4});

    dLatArcsec = 1; dLonArcsec = 1;

    tokPost = regexp(uhl, '(\d{4})\D+(\d{4})\D+(\d{4})\D+(\d{4})', 'tokens', 'once');
    if ~isempty(tokPost)
        dLatArcsec = str2double(tokPost{1});
        dLonArcsec = str2double(tokPost{2});
        nLat = str2double(tokPost{3});
        nLon = str2double(tokPost{4});
    else
        nLat = 3601; nLon = 3601;
    end

    posAfterUHL = ftell(fid);
    tag3 = fread(fid, 3, 'uint8=>char')';
    fseek(fid, posAfterUHL, 'bof');
    if strcmp(tag3, 'DSI')
        fseek(fid, 80 + 648 + 2700, 'bof');
    else
        fseek(fid, 80, 'bof');
    end

    Z = zeros(nLat, nLon, 'int16');
    for col = 1:nLon
        fread(fid, 8, 'uint8=>uint8');
        elev = fread(fid, nLat, 'int16=>int16');
        if numel(elev) ~=nLat
            fclose(fid);
            error('Truncated elevation data at column %d.', col);
        end
        fread(fid, 4, 'uint8=>uint8');
        Z(:, col) = elev;
    end
    fclose(fid);

    dLatDeg = dLatArcsec / 3600;
    dLonDeg = dLonArcsec / 3600;
    latVec = swLatDeg + (0:nLat-1)' * dLatDeg;
    lonVec = swLonDeg + (0:nLon-1)' * dLonDeg;

    Z = flipud(Z);
    latVec = flipud(latVec);

    assert(latVec(1) > latVec(end), 'latVec must decrease (North->South).');
    assert(lonVec(1) < lonVec(end), 'lonVec must decrease (West->East).');
end

function deg = dms_to_deg(dd, mm, ss, hemi)
    deg = dd + mm/60 + ss/3600;
    switch upper(hemi)
        case 'S', deg = -deg;
        case 'W', deg = -deg;
        case 'N', % +
        case 'E', % +
        otherwise
            error('Unknown hemisphere: %s', hemi);
    end
end

% WGS-84 Ellipsoid Constants
function [a, e2] = wgs84()
    a = 6378137.0;          % semi-major axis (m)
    f = 1/298.257223563;    % flattening
    e2 = f*(2-f);           % eccentricity squared
end

function [X, Y, Z] = geodetic2ecef(latDeg, lonDeg, h, a, e2)
    lat = deg2rad(latDeg);
    lon = deg2rad(lonDeg);
    sL = sin(lat); cL = cos(lat);
    sO = sin(lon); cO = cos(lon);
    N = a ./ sqrt(1 - e2*sL.^2);
    X = (N + h).*cL.*cO;
    Y = (N + h).*cL.*sO;
    Z = (N.*(1 - e2) + h).*sL;
end

function R = ecef2enu_rotation(lat0Deg, lon0Deg)
    lat0 = deg2rad(lat0Deg);
    lon0 = deg2rad(lon0Deg);
    sL = sin(lat0); cL = cos(lat0);
    sO = sin(lon0); cO = cos(lon0);
    R = [-sO,            cO,           0;
         -sL*cO,         -sL*sO,       cL;
         cL*cO,          cL*sO,        sL];
end

function [latDeg, lonDeg, h] = ecef2geodetic(X, Y, Z, a, e2)
    b = a*sqrt(1-e2);
    ep = sqrt((a^2 - b^2)/b^2);
    p = sqrt(X.^2 + Y.^2);
    th = atan2(a*Z, b*p);
    lon = atan2(Y, X);
    lat = atan2(Z + ep^2*b*sin(th).^3, p - e2*a*cos(th).^3);
    N = a ./ sqrt(1 - e2*sin(lat).^2);
    h = p ./ cos(lat) - N;
    latDeg = rad2deg(lat);
    lonDeg = rad2deg(lon);
end


