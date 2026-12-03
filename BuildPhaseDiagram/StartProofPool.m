function p = StartProofPool(nWorkers, IntlabRoot)
%STARTPROOFPOOL  Start INTLAB and this code's path on the client and on
%   every worker of a process pool with NWORKERS workers (reusing an open
%   pool), and check both are usable on every worker.
%
%   P = STARTPROOFPOOL(NWORKERS, INTLABROOT)
%   INTLABROOT defaults to the environment variable INTLAB_ROOT, the folder
%   that holds startintlab.m (INTLAB: https://www.tuhh.de/ti3/rump/intlab/).
%
%   See also RUNCROSSINGPROOFS.

if nargin < 2 || isempty(IntlabRoot)
    IntlabRoot = getenv('INTLAB_ROOT');
end
if isempty(IntlabRoot)
    error('StartProofPool:noINTLAB', ...
        'Set INTLAB_ROOT (or pass INTLABROOT) to the folder that holds startintlab.m.');
end
CodeRoot = fileparts(fileparts(mfilename('fullpath')));
initCmd  = sprintf(['addpath(''%s''); startintlab; addpath(genpath(''%s'')); ' ...
                    'rmpath(genpath(fullfile(''%s'',''.git'')));'], IntlabRoot, CodeRoot, CodeRoot);
evalin('base', initCmd);
assert(exist('intval', 'file') == 2, 'INTLAB did not start on the client.');

p = gcp('nocreate');
if isempty(p), p = parpool('Processes', nWorkers); end
pctRunOnAll(initCmd);
ok = fetchOutputs(parfevalOnAll(p, @() exist('intval', 'file') == 2 && exist('ProveCrossing', 'file') == 2, 1));
assert(all(ok), 'INTLAB or the code path is missing on a worker.');
end
