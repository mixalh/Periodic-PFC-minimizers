function ksym=symmetryfundamentaldomain(kx,ky,kz,SG)
% returns a choice for the fundamental domain for the symmetry group
%
% 1 <= SG <= 230  : 3D space groups (standard numbering)
% -17 <= SG <= -1 : 2D wallpaper groups (-SG gives the standard numbering)
% SG=0 or SG=Inf  : 1D either with reflection (SG=0) or trivial (SG=Inf)

% 3D space groups in decreasing order 
% (fundamental domain per point group)

if SG>=221 && SG<=230 
    % point group Oh
    ksym=(kx>=ky & ky>=kz & kz>=0);
elseif SG>=215 && SG<=220 
    % point group Td
    ksym=(ky >= 0 & kz >= ky & kx<=ky & kx>=-ky);
elseif SG>=207 && SG<=214
    % point group O
    ksym = (kx >=0 & ky>=kx & kz>=0 & kz<=kx ) |  ...
           (kx >0 & ky > 0 & ky<kx & kz>0 & kz<ky);
elseif SG>=200 && SG<=206
    % point group Th
    ksym = (kx >=0 & ky>=0 & kz>=0 & kz<kx & kz<ky) |  ...
                   (kx >=0 & ky>=0 & kz==kx & kz<=ky);
elseif SG>=195 && SG<=199
    % point group T
    ksym = (kx >=0 & ky>=0 & abs(kz)<kx & abs(kz)<ky) | ...
                   (kx >=0 & ky>=0 & abs(kz)==kx & abs(kz)<=ky);
elseif SG>=191 && SG<=194 
    % point group D6h
    ksym=(kx >= 0 & ky>=0 & ky<=kx & kz>=0); 
elseif SG>=187 && SG<=190 
    % point group D3h
    if SG==187 || SG==188
        % type 3m1
        ksym = (kx >= 0 & ky>=0 & kz>=0);
    else % SG==189 || SG==190
        % type 31m
        ksym = (kx >= 0 & ky>=-2*kx & 2*ky<=-kx & kz>=0);
    end
elseif SG>=183 && SG<=186 
    % point group C6v
    ksym = (kx >= 0 & ky>=0 & ky<=kx);    
elseif SG>=177 && SG<=182
    % point group D6
    ksym = (kx > 0 & ky>0 & kz>0) | (kx==0 & ky>=0 & kz>0) | (kx>=0 & ky>=kx & kz==0);    
elseif SG>=175 && SG<=176
    % point group C6h
    ksym = (kx > 0 & ky>0 & kz>=0) | (kx==0 & ky>=0 & kz>=0);    
elseif SG==174
    % point group C3h    
    ksym = (kx > 0 & ky<0 & kz>=0) | (kx==0 & ky<=0 & kz>=0);         
elseif SG>=168 && SG<=173 
    % point group C6
    ksym = (kx > 0 & ky>0 ) | (kx==0 & ky>=0);    
elseif SG>=162 && SG<=167
    % point group D3d    
    if SG==164 || SG==165 || SG==166 || SG==167
        % type 3m1
        ksym = (kx >= 0 & ky>=0 & kz>0) | (kx >= 0 & ky>=0 & ky<=kx & kz==0);
    else % SG=162 || SG==163 
        % type 31m
        ksym = (kx >= 0 & ky>=-2*kx & 2*ky<=-kx & kz>0) | (kx >= 0 & ky>=-2*kx & ky<=-kx & kz==0);
    end
elseif SG>=156 && SG<=161
    % point group C3v 
    if SG==156 || SG==158 || SG==160 || SG==161
        % type 3m1
        ksym = (kx >= 0 & ky>=0);
    else % SG==157 || SG==159
        % type 31m
        ksym = (kx >= 0 & ky>=-2*kx & 2*ky<=-kx);
    end
elseif SG>=149 && SG<=155
    % point group D3
    if SG==149 || SG==151 || SG==153
        % type 3m1
        ksym = (kx > 0 & ky>0 & kz<0) | (kx>=0 & ky>=0 & kz>=0) ;
    else % SG==150 || SG==152 || SG==154 || SG==155
        % type 31m
         ksym = (kx > 0 & ky>-2*kx & 2*ky<-kx) | (kx >= 0 & (ky==-2*kx | 2*ky==-kx) & kz>=0) ;
    end
elseif SG>=147 && SG<=148
    % point group S6
    ksym = (kx >= 0 & ky<0 & kz>0) | (kx>=0 & ky<-kx & kz==0) | (kx==0 & ky==0 & kz>=0);
elseif SG>=143 && SG<=146
    % point group C3
    ksym = (kx > 0 & ky<0) | (kx==0 & ky<=0);   
elseif SG>=123 && SG<=142
    % point group D4h
    ksym = (kx>=0 & ky>=kx & kz >=0);
elseif SG>=111 && SG<=122
    % point group D2d
    if SG<=114 || SG>=121
        % type -42m
         ksym=(kx > 0 & ky>=kx)  | (kx==0 & ky>0 & kz>=0) | (kx==0 & ky==0 & kz>=0); 
    else % SG>=115 && SG <=120
        % type -24m
         ksym=(kx >= 0 & ky>kx)  | (kx>=0 & ky==kx & kz>=0); 
    end
elseif SG>=99 && SG<=110
    % point group C4v
    ksym=(kx >= 0 & ky>=kx); 
elseif SG>=89 && SG<=98
    % point group D4
    ksym=(kx >= 0 & ky>0 & kz>0) | (kx>=0 & ky>=kx & kz==0) | (kx==0 & ky==0 & kz>=0);  
elseif SG>=83 && SG<=88
    % point group C4h     
    ksym=(kx >= 0 & ky>0 & kz>=0) | (kx==0 & ky==0 & kz>=0);  
elseif SG>=81 && SG<=82
    % point group S4
    ksym = (kx>0 & ky>0) | (kx==0 & ky>0) | (kx==0 & ky==0 & kz>=0);
elseif SG>=75 && SG<=80
    % point group C4
    ksym=(kx > 0 & ky>0) | (kx==0 & ky>=0);   
elseif SG>=47 && SG<=74
    % point group D2h
    ksym = (kx >=0 & ky >=0 & kz >=0);
elseif SG>=25 && SG<=46
    % point group C2v
    ksym=(kx >= 0 & ky>=0);
elseif SG>=16 && SG<=24
    % point group D2
    ksym=(kx > 0 & ky>0) | (kx == 0 & ky >= 0 & kz>=0) | (kx > 0 & ky >= 0 & kz>=0);   
elseif SG>=10 && SG<=15
    % point group C2h
    ksym=(kx > 0 & ky>=0) | (kx == 0 & kz >= 0 & ky>=0);   
elseif SG>=6 && SG<=9
    % point group Cs
    ksym=(ky >= 0);
elseif SG>=3 && SG<=5
    % point group C2
    ksym=(kx > 0)  | (kx == 0 & kz >= 0);   
elseif SG==2
    % point group Ci
    ksym = (kx > 0) | (kx==0 & ky > 0) | (kx==0 & ky==0 & kz>=0);
elseif SG==1 % no additional symmetry, "trivial" 
    % point group C1
    ksym = true(size(kx));

%%% 2D cases %%%

elseif SG==-1 % 2D, no additional symmetry, "trivial" 
    % point group C1 
    ksym = true(size(kx));
elseif SG==-2
    % point group C2
    ksym=(kx > 0)  | (kx == 0 & ky >= 0);   
elseif SG==-3 || SG==-4 || SG==-5 
     % point group D1
     ksym=(kx >= 0);   
elseif SG==-6 || SG==-7 || SG==-8 || SG==-9
    % point group D2
    ksym=(kx >= 0 & ky >= 0);   
elseif SG==-10 
    % point group C4
    ksym=(kx > 0 & ky>0) | (kx==0 & ky>=0);          
elseif SG==-11 || SG==-12 
    % point group D4
    ksym=(kx >= 0 & ky>=kx);    
elseif SG==-13 
    % point group C3
    ksym = (kx > 0 & ky<0) | (kx==0 & ky<=0);         
elseif SG==-14
    % point group D3 (type 3m1)
    ksym = (kx >= 0 & ky>=0);
elseif SG==-15
    % point group D3 (type 31m)
    ksym = (kx >= 0 & ky>=-2*kx & 2*ky<=-kx);
elseif SG==-16 
    % point group C6
    ksym = (kx > 0 & ky>0 ) | (kx==0 & ky>=0);    
elseif SG==-17 
    % point group D6
    ksym = (kx >= 0 & ky>=0 & ky<=kx);    

%%% 1D cases %%%

elseif SG == 0
    % point group D1
    ksym = (kx >= 0);
elseif SG == Inf % 1D, no additional symmetry, "trivial" 
    % point group C1
    ksym = true(size(kx));
    
else 
    error('This space group has not been implemented')
end



