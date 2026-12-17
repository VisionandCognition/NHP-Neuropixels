function exportSaccadeForDashboard(outDir, overwrite)
% Export per-channel saccade-task results to cache/saccade/<day>.json for the dashboard.
% Per day: channel depth + area labels, screening (4 windows), planning/execution
% flags+tuning (both modes), and direction-resolved baseline-subtracted PSTHs (go-cue locked).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'SaccadeDirection', 'code'));
if nargin < 2, overwrite = false; end
if nargin < 1 || isempty(outDir), outDir = fullfile(here, '..', 'cache', 'saccade'); end
if ~isfolder(outDir), mkdir(outDir); end
d = saccadeDataDir();
scr = load(fullfile(d, 'screening_results.mat')); scr = scr.screening;
pe  = load(fullfile(d, 'planning_execution_results.mat')); pe = pe.results;
binW = 0.025; tEdges = -0.9:binW:1.0;  % PSTH bins, relative to go-cue
files = dir(fullfile(d, '*_run-*_extracted.mat'));
for i = 1:numel(files)
    if isfile(fullfile(outDir, [files(i).name(1:8) '.json'])) && ~overwrite, continue, end
    S = load(fullfile(files(i).folder, files(i).name), 'MUA', 'tb', 'trialTable', 'Day', 'RunN', 'CHdepthUm');
    day = S.Day; dest = fullfile(outDir, [day '.json']);
    fprintf('%s ... ', day);
    nCh = size(S.MUA, 1);
    A = getChannelArea(day, S.RunN, 1:nCh, S.CHdepthUm);
    O = struct('day', day, 'run', S.RunN, 'chDepthUm', S.CHdepthUm(:)', ...
        'L6', {A.L6(:)'}, 'L5', {A.L5(:)'}, 'L4', {A.L4(:)'}, 'L3', {A.L3(:)'}, ...
        'area', {A.AssignedArea(:)'}, 'depthBelowSurfaceMm', A.DepthBelowSurfaceMm(:)');
    % screening
    k = find(arrayfun(@(s) strcmp(s.Day, day), scr), 1);
    O.screening = struct('windows', {scr(k).windowNames(:)'}, 'effect', scr(k).effect, ...
        'fdrP', scr(k).fdrP, 'responsive', scr(k).responsive(:)');
    % planning/execution, both modes
    for j = find(arrayfun(@(r) strcmp(r.data.Day, day), pe))
        r = pe(j).data; T = struct();
        for ep = {'Visual', 'Plan', 'Exec'}
            e = ep{1}; tu = r.(['tuning' e]);
            T.(lower(e)) = struct('effect', r.(['eff' e])(:)', 'responsive', r.(['resp' e 'Flag'])(:)', ...
                'prefDir', [tu.prefDir], 'resultantLen', [tu.resultantLen], 'pPerm', [tu.pPerm], ...
                'tuned', {arrayfun(@(t) string(t.tuned), tu)'});
        end
        T.windows = r.windows;
        O.planexec.(r.mode) = T;
    end
    % direction PSTHs (correct trials, go-cue locked)
    tt = S.trialTable; ok = strcmp(tt.outcome, 'correct') & ~isnan(tt.direction_deg);
    base = S.tb >= -0.9 & S.tb < -0.6;
    dirs = 0:45:315; nb = numel(tEdges) - 1; P = nan(8, nCh, nb);
    for di = 1:8
        tr = ok & tt.direction_deg == dirs(di);
        for b = 1:nb
            ti = S.tb >= tEdges(b) & S.tb < tEdges(b+1);
            P(di, :, b) = mean(S.MUA(:, tr, ti), [2 3], 'omitnan') - mean(S.MUA(:, tr, base), [2 3], 'omitnan');
        end
    end
    O.psth = struct('t0', tEdges(1), 'dt', binW, 'dirs', dirs, 'nTrials', histcounts(tt.direction_deg(ok), [dirs-22.5 382.5]), ...
        'data', round(P, 2));   % dir x ch x bin
    fid = fopen(dest, 'w'); fwrite(fid, jsonencode(O, 'ConvertInfAndNaN', true)); fclose(fid);
    fprintf('ok\n');
end
end
