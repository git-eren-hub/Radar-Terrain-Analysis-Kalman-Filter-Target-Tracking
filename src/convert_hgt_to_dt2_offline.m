function convert_hgt_to_dt2_offline(hgtFile, templateDt2, outDt2)

    %[Zh,Rh] = readgeoraster(hgtFile); (2020 ve üzeri sürümler için srtmoku yerine kullanılabilir. North - South yazma sırası değiştirilmeli !!!)
    [latlim, lonlim, swLat, swLon, latDegAbs, lonDegAbs, dosyaKonumu] = parse_hgt_name(hgtFile);
    if lonDegAbs >= 100
        uniqueRef = sprintf('%03d%02d', lonDegAbs, latDegAbs); % for example E124
    else
        uniqueRef = sprintf('%02d%02d', lonDegAbs, latDegAbs); % for example E024
    end
        
    [Zh, ~] = srtmoku(dosyaKonumu,1,latlim,lonlim,1);
    % R = georasterreference_fileconversion(refVec, [3601 3601]);
    Zh = int16(Zh);
    Zh(Zh == int16(-32768)) = int16(-32767);

    % $x^2+e^{\pi i}$ 
    n = size(Zh,1); assert(n==size(Zh,2), 'HGT must be square');
    
    fid = fopen(templateDt2, 'r', 'ieee-be'); assert(fid>0, 'Cannot open template DTED');
    UHL = fread(fid,80,'uint8=>uint8').'; % User Header Label
    DSI = fread(fid,648,'uint8=>uint8').'; % Data Set Identification
    ACC = fread(fid,2700,'uint8=>uint8').'; % Accuracy Description
    fclose(fid);

    UHL = ensureLen(UHL, 80);
    DSI = ensureLen(DSI, 648);
    ACC = ensureLen(ACC, 2700);
  
    % UHL part of the header
    UHL(1:3) = uint8('UHL');
    UHL(5:12) = uint8(dms8(swLon,true));
    UHL(13:20) = uint8(dms8(swLat,false));
    UHL(21:24) = uint8('0010');
    UHL(25:28) = uint8('0010');
   
    %DSI part of the header
    DSIchar = char(DSI);
    
    [~, tEnd] = regexp(DSIchar, '^DSIS\s+DTED2', 'start', 'end', 'once');
    if ~isempty(tEnd)
        pos = tEnd + 1;
        DSIchar(pos:pos+numel(uniqueRef)-1) = uniqueRef;
        DSI = uint8(DSIchar);
    else
        [s, e] = regexp(DSIchar, 'DTED2[0-9 ]{4,5}', 'start', 'end', 'once');
        if ~isempty(e)
            pos = s + 5;
            DSIchar(pos:pos+numel(uniqueRef)-1) = uniqueRef;
            DSI = uint8(DSIchar);
        else
            DSI = replace_first_pattern(DSI, 'DTED2[0-9]{4}', ['DTED2' uniqueRef(max(1, end-3):end)]);
        end
    end

    DSI = regex_replace_fixed_len(DSI, '01A[0-9]{4}([0-9]{8})', '01A0000$1');
    DSI = regex_replace_fixed_len(DSI, '(ARC/INFO)[0-9]{4}', 'ARC/INFO0000');
    latDSI = dms_dot0_str(swLat,false);
    lonDSI = dms_dot0_str(swLon,true); 
    DSI = replace_first_pattern(DSI, '[0-9]{6}\.0[NS]', latDSI);
    DSI = replace_first_pattern(DSI, '[0-9]{7}\.0[EW]', lonDSI);
    DSI(290:291) = uint8('00');

    L0 = floor(swLat); L1 = L0 + 1;
    G0 = floor(swLon); G1 = G0 + 1;

    latHem = 'N'; if swLat < 0, latHem = 'S'; end
    lonHem = 'E'; if swLon < 0, lonHem = 'W'; end
    latNoDot = @(D) sprintf('%02d%02d%02d%c', abs(D), 0, 0, latHem);
    lonNoDot = @(D) sprintf('%03d%02d%02d%c', abs(D), 0, 0, lonHem);

    SW = [latNoDot(L0) lonNoDot(G0)];
    NW = [latNoDot(L1) lonNoDot(G0)];
    NE = [latNoDot(L1) lonNoDot(G1)];
    SE = [latNoDot(L0) lonNoDot(G1)];

    tokens = {SW, NW, NE, SE};

    DSIchar = char(DSI);
    [startIdx, endIdx] = regexp(DSIchar, '([0-9]{6}[NS][0-9]{7}[EW])');
    cand = find(startIdx >= 200);

    if numel(cand) >= 4
        cand = cand(1:4);
        for k = 1:4
            s = startIdx(cand(k)); e = endIdx(cand(k));
            if (e - s + 1) == numel(tokens{k})
                DSIchar(s:e) = tokens{k};
            end
        end
        DSI = uint8(DSIchar);
    else
        for k = 1:min(4, numel(startIdx))
            s = startIdx(k); e = endIdx(k);
            DSIchar(s:e) = tokens{k};
        end
        DSI = uint8(DSIchar);
    end

    fo = fopen(outDt2, 'w', 'ieee-be'); assert(fo>0, 'Cannot create output DTED');
    fwrite(fo, UHL, 'uint8'); 
    fwrite(fo, DSI, 'uint8'); 
    fwrite(fo, ACC, 'uint8');
    
    leader8 = zeros(1, 8, 'uint8');
    suffix4 = zeros(1, 4, 'uint8');

    for j = 1:n
        fwrite(fo, leader8, 'uint8');
        fwrite(fo, Zh(:, j), 'int16'); 
        fwrite(fo, suffix4, 'uint8');
    end

    fclose(fo);
    fprintf('Wrote %s (profile+12)\n', outDt2);
end

% HELPER FUNCTIONS
function a = ensureLen(a, L)
    a = uint8(a(:).'); if numel(a)<L, a=[a, uint8(32*ones(1,L-numel(a)))]; elseif numel(a)>L, a=a(1:L); end
end

function s = dms_dot0_str(dd, isLon)
    signChar = 'N'; if isLon, signChar = 'E'; end
    if dd < 0, signChar = char(signChar + ('S' - 'N')); if isLon, signChar = char(signChar + ('W' - 'E')); end, end
    dd = abs(dd); D = floor(dd); mrem = (dd - D) * 60; M = floor(mrem); S = round((mrem - M) * 60);
    if isLon, s = sprintf('%03d%02d%02d.0%c', D, M, S, signChar);
    else, s = sprintf('%02d%02d%02d.0%c', D, M, S, signChar);
    end
end

function B = replace_first_pattern(B, regexPat, replStr)
    txt = char(B);
    [start, finish] = regexp(txt, regexPat, 'start', 'end', 'once');
    if ~isempty(start)
        assert(numel(replStr) == (finish-start+1), 'Replacement must keep same length.');
        txt = [txt(1:start-1) replStr txt(finish+1:end)];
        B = uint8(txt);
    end
end

function s = dms8(dd, isLon)
    if isLon, hemi = 'E'; else, hemi = 'N'; end
    if dd < 0
        if isLon, hemi = 'W'; else, hemi = 'S'; end
        dd = -dd;
    end
    D = floor(dd);
    rem = (dd - D) * 60;
    M = floor(rem);
    S = round((rem - M) * 60);
    s = sprintf('%03d%02d%02d%c', D, M, S, hemi);
end

function B = regex_replace_fixed_len(B, regexPat, replStr)
    txt = char(B);
    [start, finish, tok, match] = regexp(txt, regexPat, 'start', 'end', 'tokens', 'match', 'once');
    if ~isempty(start)
        r = regexprep(match, regexPat, replStr, 'once');
        assert(numel(r) == numel(match), 'Replacement must preserve length.');
        txt = [txt(1:start-1) r txt(finish+1:end)];
        B = uint8(txt);
    end
end

function [latlim, lonlim, swLat, swLon, latDegAbs, lonDegAbs, dosyaKonumu] = parse_hgt_name(hgtFile)
    [dosyaKonumu, name, ~] = fileparts(hgtFile);
    m = regexp(upper(name), '^([NS])(\d{2})([EW])(\d{3})$', 'tokens', 'once');
    assert(~isempty(m), 'Tile name must be like N41E024.hgt / SW10W123.hgt');
    latDeg = str2double(m{2}); if m{1}=='S', latDeg = -latDeg; end
    lonDeg = str2double(m{4}); if m{3}=='W', lonDeg = -lonDeg; end
    swLat = latDeg;
    swLon = lonDeg;
    latDegAbs = abs(latDeg);
    lonDegAbs = abs(lonDeg);
    latlim = [swLat, swLat+1];
    lonlim = [swLon, swLon+1];

end
