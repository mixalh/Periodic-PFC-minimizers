function [kappa, Inds, MinRad, K, M_all] = FindKappa(parameters, MaxCandidates)
%FINDKAPPA  Propose candidate domain-size (kappa) vectors for a space group.
%
%   For each valid combination of J wave vectors from the current
%   (K, tau=ones(J,1)) search ball -- J being the number of independent
%   length-scale parameters for the group -- solves for the kappa vector
%   placing all J of them exactly on the critical shell |k|_kappa = 1,
%   then keeps the combination only if every other mode in the ball lies
%   strictly outside that shell (min(ff) > 1, i.e. the J chosen modes are
%   genuinely the first/critical shell, not dominated by some other mode)
%   and every kappa component is comfortably positive (min(l) > 0.001).
%
%   Each valid combination is a physically distinct candidate structure
%   for the group (a different choice of critical wave vectors), not a
%   refinement of the same one, so callers (FINDMINSD) search all of them
%   independently and let the actual energy comparison decide which is
%   best.
%
%   INPUTS
%     parameters    - standard parameters struct (problem, sizing)
%     MaxCandidates - cap on the number of candidates returned, keeping
%                     the best-separated ones first (largest MINRAD, the
%                     ratio of the next-nearest mode's shell value to the
%                     critical one -- a measure of how robustly isolated
%                     the candidate's critical shell is, independent of
%                     kappa's own magnitude)                       [12]
%
%   OUTPUTS
%     kappa    - J x Ncand matrix, one candidate kappa vector per column
%     Inds     - J x Ncand matrix of reduced-ball indices of the J
%                critical wave vectors defining each candidate
%     MinRad   - 1 x Ncand vector, separation ratio for each candidate
%     K, M_all - per-candidate critical wave vectors (K(i).M) and the
%                full list of reduced-ball wave vectors (M_all)

if nargin < 2 || isempty(MaxCandidates)
    MaxCandidates = 12;
end

SG = parameters.problem.SG;
groupinfo = symmetrycharacteristics(SG);
J = groupinfo.J;
type = groupinfo.type;

[kx,ky,kz,~,~, ~, kredball]=counters(parameters.sizing,parameters.problem);
Mk = [kx(kredball) ky(kredball)  kz(kredball)];
M_all = Mk;
[N, ~] = size(Mk);

kappa = [];
MinRad = [];
Inds = [];

if strcmp(type,'ortho') || strcmp(type,'oblique')
    %
    if J == 1
        k = Mk(:,1).^2;
        k(k==0) = [];
        [~, ind] = sort(k,'ascend');
        Inds = ind(1);
        kappa = 1/k(ind(1));
        MinRad = k(ind(2))/k(ind(1));
    elseif J == 2
        Mk = Mk(:,1:2);
        for i=1:(N-1)
            for j=(i+1):(N)
                MM = Mk([i j], :);
                MM = MM.^2;
                if rcond(MM) > 1e-8
                    l = MM\[1;1];
                    ff = Mk.^2*l;
                    ff([i j]) = [];
                    if min(ff) >= 1 && min(l) > .001
                        kappa = [kappa l];
                        MinRad = [MinRad min(ff)];
                        v = [i;j];
                        Inds = [Inds v];
                    end
                end
            end
        end
    elseif J == 3
        for i=1:(N-2)
            for j=(i+1):(N-1)
                for k=(j+1):N
                    MM = Mk([i j k], :);
                    MM = MM.^2;
                    if rcond(MM) > 1e-8
                        l = MM\[1;1;1];
                        ff = Mk.^2*l;
                        ff([i j k]) = [];
                        if min(ff) > 1 && min(l) > .001
                            kappa = [kappa l];
                            MinRad = [MinRad min(ff)];
                            v = [i;j;k];
                            Inds = [Inds v];
                        end
                    end
                end
            end
        end
    end

    % Remove permutation-equivalent kappa columns (J > 1 only).
    % Two columns are permutation-equivalent when their sorted values agree
    % to within a relative tolerance; e.g. [a b c] and [a c b] are the
    % same crystal structure with axes relabelled.  Keep only the first
    % occurrence so that FindMinSD (and RunDirectMin) do not search the
    % same structure multiple times.
    if J > 1 && size(kappa,2) > 1
        keep = true(1, size(kappa,2));
        for ii = 1:size(kappa,2)
            if ~keep(ii), continue; end
            ki_sorted = sort(kappa(:,ii));
            for jj = ii+1:size(kappa,2)
                if ~keep(jj), continue; end
                kj_sorted = sort(kappa(:,jj));
                if max(abs(ki_sorted - kj_sorted)) < 1e-6 * max(abs(ki_sorted))
                    keep(jj) = false;
                end
            end
        end
        kappa  = kappa(:, keep);
        Inds   = Inds(:, keep);
        MinRad = MinRad(keep);
    end
    %
elseif strcmp(type,'tetra')
    %
    if J==1
        k = Mk(:,1).^2 + Mk(:,2).^2;
        k(k==0) = [];
        [~, ind] = sort(k,'ascend');
        Inds = ind(1);
        kappa = 1/k(ind(1));
        MinRad = k(ind(2))/k(ind(1));
    elseif J == 2
        Mk = [(Mk(:,1).^2 + Mk(:,2).^2) Mk(:,3).^2];
        for i=1:(N-1)
            for j=(i+1):(N)
                MM = Mk([i j], :);
                %MM = MM.^2;
                if rcond(MM) > 1e-8
                    l = MM\[1;1];
                    ff = Mk*l;
                    ff([i j]) = [];
                    if min(ff) > 1 && min(l) > .001
                        kappa = [kappa l];
                        MinRad = [MinRad min(ff)];
                        v = [i;j];
                        Inds = [Inds v];
                    end
                end
            end
        end
    end
    %
elseif strcmp(type,'cubic')
    %
    k = Mk(:,1).^2 + Mk(:,2).^2 + Mk(:,3).^2;
    [~, ind] = sort(k,'ascend');
    Inds = ind(1);
    kappa = 1/k(ind(1));
    MinRad = k(ind(2))/k(ind(1));
    %
elseif strcmp(type,'hex') || strcmp(type,'tri')
    %
    if J == 1
        k = Mk(:,1).^2 + Mk(:,1).*Mk(:,2) + Mk(:,2).^2;
        k(k==0) = [];
        [~, ind] = sort(k,'ascend');
        Inds = ind(1);
        kappa = 1/k(ind(1));
        MinRad = k(ind(2))/k(ind(1));
    elseif J == 2
        Mk = [(Mk(:,1).^2 + Mk(:,1).*Mk(:,2) + Mk(:,2).^2) Mk(:,3).^2];
        for i=1:(N-1)
            for j=(i+1):(N)
                MM = Mk([i j], :);
                %MM = MM.^2;
                if rcond(MM) > 1e-8
                    l = MM\[1;1];
                    ff = Mk*l;
                    ff([i j]) = [];
                    if min(ff) > 1 && min(l) > .001
                        kappa = [kappa l];
                        MinRad = [MinRad min(ff)];
                        v = [i;j];
                        Inds = [Inds v];
                    end
                end
            end
        end

    end
end

% Cap the number of candidates tried downstream, keeping the best-
% separated ones first (largest MinRad). Previously this kept only the
% top J candidates sorted by sum(kappa.^2) descending -- an arbitrary
% criterion with no connection to J (the number of independent length
% scales, not the number of distinct candidate structures worth trying)
% that silently discarded valid, possibly lower-energy candidates before
% FindMinSD ever got a chance to try them.
[~, N] = size(kappa);
if N > MaxCandidates
    [~, ind] = sort(MinRad,'descend');
    kappa  = kappa(:,ind(1:MaxCandidates));
    Inds   = Inds(:,ind(1:MaxCandidates));
    MinRad = MinRad(ind(1:MaxCandidates));
end

if isempty(kappa)
    kappa = ones(J,1);
    Inds = 1;
    MinRad = 1;
end

Mk = [kx(kredball) ky(kredball)  kz(kredball)];
[m,n] = size(Inds);
for i=1:n
    for j=1:m
        M(j,:) = Mk(Inds(j,i),:);
    end
    K(i).M = M;
end