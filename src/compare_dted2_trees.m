function compare_dted2_trees(createdRoot, sampleRoot)
    
    % createdRoot = "Private";
    % sampleRoot = "Private";

    if nargin < 2
        error('Provide createdRoot and sampleRoot directories');
    end
    assert(isfolder(createdRoot), 'createdRoot not found: %s', createdRoot);
    assert(isfolder(sampleRoot), 'sampleRoot not found: %s', sampleRoot);

    lonDirs = dir(createdRoot);
    lonDirs = lonDirs([lonDirs.isdir]);
    lonDirs = lonDirs(~ismember({lonDirs.name}, {'.', '..'}));

    results = [];
    nomatchList = {};

    tileCount = 0;
    matchCount = 0;

    for d = 1:numel(lonDirs)
        lonName = lonDirs(d).name;
        createdLonPath = fullfile(createdRoot, lonName);
        if ~isfolder(createdLonPath), continue; end

        dt2Files = dir(fullfile(createdLonPath, '*.dt2.'));
        for k = 1:numel(dt2Files)
            tileCount = tileCount + 1;

            fn = dt2Files(k).name;
            createdFile = fullfile(createdLonPath, fn);
            sampleFile = fullfile(sampleRoot, lonName, fn);

            if ~isfile(sampleFile)
                fprintf('no match: %s\n', relative_path(createdFile, createdRoot)),
                nomatchList{end+1, 1} = fullfile(lonName, fn);
                continue;
            end

            try
                Z1 = read_dt2_matrix(createdFile);
                Z2 = read_dt2_matrix(sampleFile);
            catch ME
                warning('Read error for %s or %s: %s', createdFile, sampleFile, ME.message);
                continue;
            end

            if ~isequal(size(Z1), size(Z2))
                warning('Size mismatch for %s (created %dx%d vs sample %dx%d). Skipping.', fullfile(lonName, fn), size(Z1, 1), size(Z1, 2), size(Z2, 1), size(Z2, 2));
                continue;
            end

            % Can arrange lines with comment/uncomment according to wanted outputs
            D = double(Z1) - double(Z2);
            meanSigned = mean(D(:), 'omitnan');
            % meanAbs = mean(abs(D(:)), 'omitnan');
            rmsDiff = sqrt(mean(D(:).^2, 'omitnan'));
            minDiff = min(D(:));
            maxDiff = max(D(:));

            matchCount = matchCount + 1;

            % Can arrange lines with comment/uncomment according to wanted outputs
            rec.relPath = fullfile(lonName, fn);
            rec.meanSigned = meanSigned;
            % rec.meanAbs = meanAbs;
            rec.rms = rmsDiff;
            rec.minDiff = minDiff;
            rec.maxDiff = maxDiff;
            rec.nzCreated = nnz(Z1);
            rec.nzSample = nnz(Z2);

            results = [results; rec];

            % Can arrange lines with comment/uncomment according to wanted outputs
            % fprintf('OK: %-16s | mean= %+8.3f | mean| |= %8.3f | min=%6.0f max=%6.0f\n', rec.relPath, meanSigned, meanAbs, minDiff, maxDiff);
            fprintf('OK: %-16s | mean= %+8.3f | rms= %8.3f | min=%6.0f max=%6.0f\n', rec.relPath, meanSigned, rmsDiff, minDiff, maxDiff);
            % fprintf('OK: %-16s | mean= %+8.3f | min=%6.0f max=%6.0f\n', rec.relPath, meanSigned, minDiff, maxDiff);
        end
    end

    fprintf('\nSummary: scanned %d tiles under createdRoot; matched %d tiles in samples.\n', tileCount, matchCount);

    if ~isempty(results)
        T = struct2table(results);
        [~, idx] = sort(abs(T.meanSigned), 'descend');
        T = T(idx, :);
        disp(T(1:min(height(T), 20), :));

        outCsv = fullfile(createdRoot, 'dted2_compare_summary.csv');
        try
            writetable(T, outCsv);
            fprintf('Saved detailed summary to: %s\n', outCsv);
        catch
            warning('Could not write summary CSV to %s', outCsv);
        end
    else
        fprintf('No matched tiles to compare.\n');
    end

    if ~isempty(nomatchList)
        fprintf('\nTiles with no match in samples (%d):\n', numel(nomatchList));
        for i=1:min(numel(nomatchList), 50)
            fprintf(' %s\n', nomatchList{i});
        end
        if numel(nomatchList) > 50
            fprintf(' ... and %d more.\n', numel(nomatchList)-50);
        end
    end
end


% HELPER FUNCTIONS

function Z = read_dt2_matrix(filePath)
    n = 3601;
    
    fid = fopen(filePath, 'r', 'ieee-be');
    if fid < 0, error('Cannot open %s', filePath); end
    cleaner = onCleanup(@() fclose(fid));

    fseek(fid, 80 + 648 + 2700, 'bof');

    Z = zeros(n, n, 'int16');

    leaderBytes = 8; suffixBytes = 4;

    for j = 1:n
        fseek(fid, leaderBytes, 'cof');

        col = fread(fid, n, 'int16=>int16');
        if numel(col) ~= n
            error('Unexpected EOF while reading column %d of %s', j, filePath);
        end
        Z(:, j) = flipud(col);

        fseek(fid, suffixBytes, 'cof');
    end
end

function rp = relative_path(fullpath, root)
    fp = strrep(fullpath, filesep, '/');
    rt = strrep(root, filesep, '/');
    i = strfind(lower(fp), lower(rt));
    if ~isempty(i) && i(1)==1
        rp = fp(numel(rt)+2:end);
    else
        rp = fullpath;
    end
end
