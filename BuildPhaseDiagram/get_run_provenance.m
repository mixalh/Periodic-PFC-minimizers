function p = get_run_provenance()
%GET_RUN_PROVENANCE  Snapshot of code version/environment for a pipeline run.
%   Every stage's save() call includes this alongside its explicit run
%   parameters, so that any saved .mat file records not just the parameter
%   values that were exposed as named variables, but also which version of
%   the code produced it -- covering defaults buried inside called functions
%   that weren't worth threading through as explicit parameters.
%
%   OUTPUT (all fields degrade to 'unknown'/NaN if git isn't available,
%   rather than erroring -- this must never break a run):
%     .timestamp      - datestr at time of call
%     .matlab_version - MATLAB version string
%     .git_commit     - short git commit hash of the working tree
%     .git_dirty      - true if there were uncommitted changes, NaN if unknown

p.timestamp      = datestr(now, 'yyyy-mm-dd HH:MM:SS');
p.matlab_version = version;
p.git_commit     = 'unknown';
p.git_dirty      = NaN;

try
    [status, out] = system('git rev-parse --short HEAD');
    if status == 0
        p.git_commit = strtrim(out);
        [status2, out2] = system('git status --porcelain');
        if status2 == 0
            p.git_dirty = ~isempty(strtrim(out2));
        end
    end
catch
    % leave defaults -- provenance is best-effort, never fatal
end

end
