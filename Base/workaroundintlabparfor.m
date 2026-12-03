function workaroundintlabparfor(~)
% gives every worker of the parallel pool the INTLAB settings, so that parfor accepts intvals

global INTLAB_CONST
IC=INTLAB_CONST;
pool=gcp;
wait(parfevalOnAll(pool,@dummy,0,IC));
end

function dummy(IC)
global INTLAB_CONST
INTLAB_CONST=IC;
end
