function groupinfo = symmetrycharacteristics(SG)
% returns some characteristics of the group, namely
% groupinfo.order : order of the group modulo the primitive lattice (centering translations included)
% groupinfo.type  : 'ortho', 'tetra', 'tri', 'hex', 'cubic' or 'oblique'
% groupinfo.dim   : essential physical dimension (3,2 or 1)
% groupinfo.J     : number of independent length scales
% groupinfo.thirdrootunity : true/false computations involve 3rd root of unity (no longer used)
%
% 1 <= SG <= 230  : 3D space groups (standard numbering)
% -17 <= SG <= -1 : 2D wallpaper groups (-SG gives the standard numbering)
% SG=0 or SG=Inf  : 1D either with reflection (SG=0) or trivial (SG=Inf).

groupinfo.order=symmetrize(1,SG);
if SG >= 1 && SG <= 15
    groupinfo.type = 'oblique'; %mono/triclinic
elseif SG >= 16 && SG <= 74
    groupinfo.type = 'ortho';
elseif SG >= 75 && SG <= 142
    groupinfo.type = 'tetra';
elseif SG >= 143 && SG <= 167
    groupinfo.type = 'tri';
elseif SG >= 168 && SG <= 194
    groupinfo.type = 'hex';
elseif SG >= 195 && SG <= 230
    groupinfo.type = 'cubic';
elseif SG == 0 || SG == Inf  %% 1D cases
    groupinfo.type = 'ortho';
elseif SG <= -1 && SG >= -17 %% 2D cases
    if -SG>=1 && -SG<=2
        groupinfo.type = 'oblique'; 
    elseif -SG>=3 && -SG<=9
        groupinfo.type = 'ortho';
    elseif -SG>=10 && -SG<=12
        groupinfo.type = 'tetra';   
    elseif -SG>=13 && -SG<=15
        groupinfo.type = 'tri';
    elseif -SG>=16 && -SG<=17
        groupinfo.type = 'hex';
    end
else
    error('Mismatch: this group number is incorrect');
end

% essential physical dimension 
if SG >=1 && SG <= 230
    groupinfo.dim = 3;
elseif -SG >= 1 && -SG <= 17
    groupinfo.dim = 2;
elseif SG==0 || SG==Inf
    groupinfo.dim = 1;
end

% number of independent length scales
if strcmp(groupinfo.type,'cubic')
    groupinfo.J = 1;
elseif strcmp(groupinfo.type,'ortho') || strcmp(groupinfo.type,'oblique')
    groupinfo.J = groupinfo.dim;
elseif any(strcmp(groupinfo.type,{'hex','tri','tetra'}))
    groupinfo.J = groupinfo.dim - 1;
end    

% technical/coding issue
% these groups involve shifts over 1/3 domain length
% leading to third roots of unity
% which are not exactly represented in floats
% hence need to take care of some rounding in the group orbit indexing
% (no longer used: counters.m now uses cintval(-1) in all interval runs)
if any(SG==[144:146 148 151:155 160 161 166 167 169:172 178:181])
    groupinfo.thirdrootunity=true;
else
    groupinfo.thirdrootunity=false;
end

end



