function status = CombineCrossingSides(Sp, Sm)
%COMBINECROSSINGSIDES  Verdict for one boundary point from its two side
%   results (PROVECROSSING.M Sides rows): 'verified' iff both sides are
%   'signed' with opposite signs (E_A - E_B proved positive on one side and
%   negative on the other); 'no sign change' if both are signed alike;
%   otherwise the first failing side's status ('newton failed' | 'proof
%   failed' | 'gap too small').
%
%   See also PROVECROSSING, PROVECROSSINGSBATCH.

if strcmp(Sp.status, 'signed') && strcmp(Sm.status, 'signed')
    if Sp.sign ~= Sm.sign
        status = 'verified';
    else
        status = 'no sign change';
    end
elseif ~strcmp(Sp.status, 'signed')
    status = Sp.status;
else
    status = Sm.status;
end
end
