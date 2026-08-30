function dted2_enu_kf_test()
    dt2File = 'N36.dt2';
    radar_rc = [1801, 1801];  % radar location
    start_rc = [1401, 1401];      % initial location 
    end_rc = [2201, 2201];      % last location
    T = 500;                  % sample number
    dt = 0.1;                 % sample period (s)
    % height_offset_m = 10;

    altitude_msl = 500;
    use_measurement_noise = true;
    meas_noise_std = [2; 2; 1]*10;
    process_accel_std = 0.5;
    rms_threshold = 50;   % meters

    [Z, latVec, lonVec] = read_dted2_from_header(dt2File);
    Z = double(Z);

    Z_inc = flipud(Z);
    lat_inc = flipud(latVec);
    lon_inc = lonVec;

    radar_lat = latVec(radar_rc(1));  % deg
    radar_lon = lonVec(radar_rc(2));  % deg   
    radar_Hmsl = double(Z(radar_rc(1), radar_rc(2)));  % DTED is MSL
    [a, e2] = wgs84();

    [XR, YR, ZR] = geodetic2ecef(radar_lat, radar_lon, radar_Hmsl, a, e2);
    R_ecef2enu = ecef2enu_rotation(radar_lat, radar_lon);  % ECEF -> ENU

    rows_f = linspace(start_rc(1), end_rc(1), T);
    cols_f = linspace(start_rc(2), end_rc(2), T);

    lat_path = interp1(1:numel(latVec), latVec, rows_f, 'linear');     % deg
    lon_path = interp1(1:numel(lonVec), lonVec, cols_f, 'linear');     % deg

    H_dted = interp2(lon_inc, lat_inc, Z_inc, lon_path, lat_path, 'linear');
    nanmask = isnan(H_dted);
    if any(nanmask)
        H_dted(nanmask) = interp2(lon_inc, lat_inci, Z_inc, lon_path(nanmask), lat_path(nanmask), 'nearest');
    end

    H_plane = altitude_msl * ones(1, T);

    [XO, YO, ZO] = geodetic2ecef(lat_path, lon_path, H_plane, a, e2);  % Geodetic -> ECEF -> ENU (relative to radar)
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
    R = diag(meas_noise_std.^2);

    v0 = (z_meas(:,2) - z_meas(:,1)) /dt;
    xk = [z_meas(:,1); v0];       % initial states / [x y z vx vy vz]
    Pk = blkdiag(10*eye(3), 100*eye(3));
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

    est_ecef = (R_ecef2enu') * est_enu + [XR; YR; ZR];
    [est_lat, est_lon, est_h] = ecef2geodetic(est_ecef(1,:), est_ecef(2,:), est_ecef(3,:), a, e2);

    delta = est_h - H_dted;
    valid = ~isnan(delta);
    
    err = est_h - H_dted;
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

    t = (0:T-1)*dt;
    
    figure;
    plot3(est_enu(1,:), est_enu(2,:), est_enu(3,:), '-', 'LineWidth', 1.2, 'DisplayName', 'KF ENU'); hold on;
    % surf(EastGrid, NorthGrid, UpGrid, Z_sub, 'EdgeColor','none');
    plot3(z_meas(1,:), z_meas(2,:), z_meas(3,:), '.', 'DisplayName', 'Measured ENU');
    grid on; xlabel('East (m)'); ylabel('North (m)'); zlabel('Up (m)');
    title('ENU Track (KF vs Measured)');
    legend('Location', 'best');

    figure;
    plot(t, H_dted, 'DisplayName', 'DTED ground (MSL)'); hold on;
    plot(t, est_h, 'LineWidth', 1.3, 'DisplayName', 'KF altitude (MSL, est)');
    grid on; xlabel('t (s)'); ylabel('Height (m)');
    title('MSL Altitude vs DTED');
    legend('Location', 'best');

    figure
    plot(t, err, 'DisplayName', 'KF MSL - DTED MSL'); yline(0, 'k-');
    grid on; xlabel('t (s)'); ylabel('Error (m)'); title('Altitude difference (MSL)'); legend('Location', 'best');

    idx_head = 1:5; idx_tail = T-4:T;
    fprintf('\nFirst 5 [lat deg, lon deg, DTED m, KF_MSL m, difference m]\n');
    disp([est_lat(idx_head).', est_lon(idx_head).', H_dted(idx_head).', est_h(idx_head).', err(idx_head).']);
    fprintf('Last 5 [lat deg, lon deg, DTED m, KF_MSL m, difference m]\n');
    disp([est_lat(idx_tail).', est_lon(idx_tail).', H_dted(idx_tail).', est_h(idx_tail).', err(idx_tail).']);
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


