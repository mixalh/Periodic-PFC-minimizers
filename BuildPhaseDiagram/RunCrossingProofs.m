%RUNCROSSINGPROOFS  Rigorous change-of-energy-ordering proofs (INTLAB
%   interval arithmetic) across every phase-boundary point in
%   PROOFSITES.MAT, run headless:
%
%     caffeinate -i matlab -batch RunCrossingProofs
%
%   One PARFEVAL per side of each boundary point (PROVECROSSINGSBATCH.M,
%   PROVECROSSING.M); blocks until all have finished so the -batch session
%   stays alive. Output: ProofResults_Crossings.mat / .log / .done (this
%   folder); combine with SUMMARIZECROSSINGS.M.
%
%   Environment variables: INTLAB_ROOT, PROOF_WORKERS (default 15),
%   PROOF_SUBSET (optional: number of smallest points to run, for testing).
%
%   See also STARTPROOFPOOL, PROVECROSSINGSBATCH, SUMMARIZECROSSINGS.

nWorkers = str2double(getenv('PROOF_WORKERS'));
if isnan(nWorkers), nWorkers = 15; end
Here = fileparts(mfilename('fullpath'));
addpath(Here);
p = StartProofPool(nWorkers);

L = load(fullfile(Here, 'ProofSites.mat'), 'Sites');
Sites = L.Sites;
OutFile = fullfile(Here, 'ProofResults_Crossings.mat');
nSub = str2double(getenv('PROOF_SUBSET'));
if ~isnan(nSub)
    % testing: keep only the nSub boundary points with the fewest coefficients
    Pts = CrossingPointsFromSites(Sites);
    sz = arrayfun(@(q) local_nb(q.xa) + local_nb(q.xb), Pts);
    [~, o] = sort(sz);
    keep = Pts(o(1:min(nSub, end)));
    Sites = Sites(ismember([[Sites.curve]', [Sites.idx]'], [[keep.curve]', [keep.idx]'], 'rows'));
    OutFile = fullfile(tempdir, 'ProofResults_Crossings_test.mat');
end
F = ProveCrossingsBatch(Sites, OutFile, struct('proveOpts', struct('UseIntval', true)));
fprintf('%s  submitted %d side tasks on %d workers -> %s\n', datestr(now, 'HH:MM:SS'), numel(F), p.NumWorkers, OutFile); %#ok<TNOW1,DATST>

doneFile = strrep(OutFile, '.mat', '.done');
while ~isfile(doneFile)
    pause(30);   % lets the afterEach / afterAll callbacks run on the client
end
% afterAll can fire before the last afterEach has saved: wait for every
% successful future's row (5 min cap)
nExpect = nnz(arrayfun(@(f) isempty(f.Error), F));
t1 = tic;
while toc(t1) < 300
    R_ = load(OutFile, 'Results');
    if numel(R_.Results) >= nExpect, break; end
    pause(5);
end
SummarizeCrossings(OutFile);
fprintf('%s  all side tasks finished\n', datestr(now, 'HH:MM:SS')); %#ok<TNOW1,DATST>

function n = local_nb(x)
if isempty(x), n = 0; else, n = numel(x.b); end
end
