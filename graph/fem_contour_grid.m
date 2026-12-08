%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Electric potential sampling for contour plots
%
% Input:
% f     : native FEM solution returned by solve_laplace.
% nx,nz : numbers of horizontal and vertical display samples.
%
% Output:
% XX,ZZ : rectangular display coordinates.
% U     : potential sampled at the display coordinates.
%
% Subdivide each six-node triangle into four display triangles and
% interpolate potential onto the display grid. This interpolation is
% used only for plotting.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [XX,ZZ,U] = fem_contour_grid(f,nx,nz)

    t = f.triangles;
    faces = [t(:,[1 4 6]);t(:,[4 2 5]);t(:,[6 5 3]);t(:,[4 5 6])];
    mesh = triangulation(faces,f.points);
    x = linspace(min(f.points(:,1)),max(f.points(:,1)),nx);
    z = linspace(0,f.p.Htop,nz);
    [XX,ZZ] = meshgrid(x,z);
    [cell_id,bary] = pointLocation(mesh,[XX(:),ZZ(:)]);
    assert(all(isfinite(cell_id)),'Contour grid extends outside the FEM mesh.');
    ids = faces(cell_id,:);
    U = reshape(sum(bary.*f.phi(ids),2),size(XX));
    assert(isreal(U) && all(isfinite(U(:))),'Invalid FEM contour samples.');
end
