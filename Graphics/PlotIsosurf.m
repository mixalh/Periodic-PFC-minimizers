function plotisosurf(x,y,z,u,value,viewangle)
%  nice(!) plot of level surface where function u is equal to value
%
%  x,y,z:    vectors specifying grid for x,y,z values (assuming MESHGRID format)
%  u    :    3 dimensional array of function values at 3D grid specified by x,y,z
%            
% if viewangle is provided, it uses view(viewangle); 
% if not it will use the standard view in 3D

newplot
x = real(x);
y = real(y);
z = real(z);
u = real(u);

h = patch(isosurface(x,y,z,u,value),...
	'FaceColor',[.8 0 0],...
	'EdgeColor','none',...
	'AmbientStrength',.2,...
	'SpecularStrength',1,...
    'SpecularExponent',8,...
    'SpecularColorReflectance',0.5,...
	'DiffuseStrength',.5);
plotisonormals(x,y,z,u,h)

patch(isocaps(x,y,z,u,value),...
	'FaceColor','interp',...
	'EdgeColor','none')

colormap jet

daspect([1 1 1]);
if nargin < 6
    view(3);
else
    view(viewangle);
end

set(gcf,'Renderer','zbuffer');

lighting gouraud;
axis tight;
%axis off;
camlight; 
