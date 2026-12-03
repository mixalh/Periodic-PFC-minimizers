function LogProgress(fmt, varargin)
%LOGPROGRESS  Append one timestamped line to EquiEnergyProgress.log in the
%   current directory, IN ADDITION to whatever fprintf already prints to
%   the command window.
%
%   WHY THIS EXISTS: a script run through an external harness that
%   captures command-window output programmatically (e.g. via evalc) may
%   never route that output to the actual interactive Command Window at
%   all -- so a human watching the live session sees nothing, even while
%   the run is genuinely progressing. Plain file I/O sidesteps that
%   entirely: both a person (open the file) and an external tool (read the
%   file) can check real progress independent of how the run was
%   launched. Opens/writes/closes every call (not kept open) so the file
%   is always flushed and readable mid-run, not just at the end.
%
%   See also BUILDEQUIENERGYCURVES, TRACECOEXISTENCECURVE,
%   TRACEREALVSUNIFORMCURVE.

msg = sprintf(fmt, varargin{:});
fid = fopen('EquiEnergyProgress.log', 'a');
if fid > 0
    fprintf(fid, '%s  %s\n', datestr(now, 'HH:MM:SS'), msg);
    fclose(fid);
end
end
