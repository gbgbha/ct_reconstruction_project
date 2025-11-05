function out = cbbpj(g, uoff, voff, du, dv, R0, D, xoff, yoff, zoff, dx, dy, dz, Nx, Ny, Nz)
% assuming input g has the format g(u,v,lambda)
Nu = size(g,1);
Nv = size(g,2);
Nlambda = size(g,3); % number of lambdas is given in third dimension

dlambda = 2*pi/Nlambda;
lambdas = dlambda*(0:(Nlambda-1));

u = ((0:(Nu-1)) - uoff)*du;
v = ((0:(Nv-1)) - voff)*dv;
[U,V] = meshgrid(u,v);

x = ((0:(Nx-1)) - xoff)*dx;
y = ((0:(Ny-1)) - yoff)*dy;
z = ((0:(Nz-1)) - zoff)*dz;

[X,Y] = meshgrid(x,y);
% [X3,Y3,Z3] = meshgrid(x,y,z);  % is this necessary?

out = zeros(Nx,Ny,Nz);
for k = 1:Nz
    zk = z(k);
    S = zeros(Nx,Ny);
    for i = 1:Nlambda
        lambda = lambdas(i);
        tmp = 1./(R0 - X*cos(lambda) - Y*sin(lambda));
        Uq = D*tmp.*(-X*sin(lambda) + Y*cos(lambda));
        Vq = D*tmp*(zk - zoff);
        W = (D*tmp).^2; % weight matrix
        
        G = g(:,:,i)'; % transpose... but why?
%       Gq = interp2(U,V,G,Uq,Vq); % interp2 returns NaN, why?
            Gq = interp2(U,V,G,Uq,Vq,'linear',0);
        S = S + (W.*Gq)';
        
    end % end for-loop through Nlambda
    out(:,:,k) = dlambda*S;
end % end for-loop through Nz
end % end function