baseDir = 'Private';
srtm1Dir = fullfile(baseDir, 'SRTM1');
dted2Dir = fullfile(baseDir, 'DTED2');

templateDt2 = fullfile(baseDir, 'N36.dt2'); % Any DTED2 (.dt2) file as a template

overwriteExisting = true; % make 'false' to not writing already created files.
dryRun = false; % make 'true' to checking (it will not write and create files when it is 'true')

if ~isfolder(srtm1Dir)
    error('SRTM1 folder not found: %s', srtm1Dir);
end

if ~isfolder(dted2Dir)
    mkdir(dted2Dir);
end

if ~isfile(templateDt2)
    error('Template DTED2 not found: %s', templateDt2);
end

hgtFiles = dir(fullfile(srtm1Dir, '*.hgt'));
if isempty(hgtFiles)
    hgtFiles = dir(fullfile(srtm1Dir, '*.HGT'));
end

if isempty(hgtFiles)
    error('NO .hgt files found in %s', srtm1Dir);
end

fprintf('Found %d HGT tiles.\n', numel(hgtFiles));

nOK = 0; nSkip = 0; nFail = 0;

for k = 1:numel(hgtFiles)
    inName = hgtFiles(k).name;
    inPath = fullfile(srtm1Dir, inName);

    tok = regexp(upper(inName), '^([NS])(\d{2})([EW])(\d{3})\.HGT$', 'tokens', 'once');
    if isempty(tok)
        warning('Skipping file with unexpected name: %s', inName);
        nSkip = nSkip + 1;
        continue;
    end
    latHem = tok{1};
    latDeg = str2double(tok{2});
    lonHem = tok{3};
    lonDeg = str2double(tok{4});

    subFolderName = sprintf('%s%03d', lonHem, lonDeg);
    subFolderPath = fullfile(dted2Dir, subFolderName);
    if ~isfolder(subFolderPath)
        if ~dryRun, mkdir(subFolderPath); end
        fprintf('Created folder: %s\n', subFolderPath);
    end

    outName = sprintf('%s%02d.dt2', latHem, latDeg);
    outPath = fullfile(subFolderPath, outName);

    if ~overwriteExisting && isfile(outPath)
        fprintf('Skip existing: %s\n', outPath);
        nSkip = nSkip + 1;
        continue;
    end

    fprintf('[%3d/%3d] %s --> %s\n', k, numel(hgtFiles), inName, outPath);

    if dryRun
        nOK = nOK + 1;
        continue;
    end

    try
        convert_hgt_to_dt2_offline(inPath, templateDt2, outPath);
        nOK = nOK + 1;
    catch ME
        warning('FAILED on %s: %s', inName, ME.message);
        nFail = nFail + 1;
    end
end

fprintf('\nDONE. Success: %d | Skipped: %d | Failed: %d\n', nOK, nSkip, nFail);

