function [kx,ky,kz,knorm,Deltakj,ksymball,kredball,symmetry,groupinfo] = CachedCounters(parsizing, parproblem)
%CACHEDCOUNTERS  Persistent-cache wrapper around Base/counters.m's full
%   (nargout>5, symmetry-ball) output plus symmetrycharacteristics(SG),
%   for use only by DETERMINEF_CACHED, DETERMINEDF_CACHED and
%   ANALYTICDFDM within this package's pseudo-arclength continuation hot
%   path (NSolve_Cont_M/ContMPA).
%
%   counters()'s expensive part (SYMMETRIZE over the full-size tensor)
%   depends only on parsizing.{N,K,tau} and parproblem.{SG,fixedmean} --
%   never on the solution x or on parproblem.mean. Within a single
%   NSolve_Cont_M corrector solve (and typically across many ContMPA
%   predictor steps, until CheckResize changes the tensor size) all of
%   those are held fixed. Base/determineF.m and Base/determineDF.m each
%   independently call counters() with this expensive path on every
%   single call -- i.e. every Newton iteration -- even though the result
%   never changes in between. This wrapper caches that result once and
%   shares it across all three call sites, so at most one real
%   computation happens per change of (SG,fixedmean,N,K,tau) instead of
%   up to three per Newton iteration.
%
%   Falls back to calling counters() fresh every time (no caching) if
%   tau/N/K aren't plain doubles (e.g. interval types), to avoid any risk
%   of a stale/ambiguous cache key in the verified-numerics path.
%
%   Base/counters.m and Base/symmetrycharacteristics.m are NOT modified --
%   this file lives in BuildPhaseDiagram and simply avoids calling them
%   redundantly from the continuation code.

persistent cache_key cache_kx cache_ky cache_kz cache_knorm cache_Deltakj ...
    cache_ksymball cache_kredball cache_symmetry cache_groupinfo

SG = parproblem.SG;
useCache = isa(parsizing.tau,'double') && isa(parsizing.N,'double') && isa(parsizing.K,'double');
if useCache
    key = [SG, double(parproblem.fixedmean), parsizing.K, parsizing.N(:)', parsizing.tau(:)'];
else
    key = [];
end

if useCache && ~isempty(cache_key) && isequal(cache_key, key)
    kx = cache_kx; ky = cache_ky; kz = cache_kz; knorm = cache_knorm;
    Deltakj = cache_Deltakj; ksymball = cache_ksymball; kredball = cache_kredball;
    symmetry = cache_symmetry; groupinfo = cache_groupinfo;
else
    groupinfo = symmetrycharacteristics(SG);
    [kx,ky,kz,knorm,Deltakj,ksymball,kredball,symmetry] = counters(parsizing, parproblem);
    if useCache
        cache_key = key;
        cache_kx = kx; cache_ky = ky; cache_kz = kz; cache_knorm = knorm;
        cache_Deltakj = Deltakj; cache_ksymball = ksymball; cache_kredball = kredball;
        cache_symmetry = symmetry; cache_groupinfo = groupinfo;
    end
end

end
