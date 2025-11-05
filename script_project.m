%appearance of the two phantoms for which cone beam data should be created
%and recontructed from

close all
clear all
% colormap gray

% E1=object(1);
E1=object(1);
E2=object(2);
% 
% vol1=myphantom3D(256,256,256,0.05,0.05,0.05,512,512,512,E1);
% vol2=myphantom3D(256,256,256,0.05,0.05,0.05,512,512,512,E2);
% figure,imshow([squeeze(vol1(256,:,:)) squeeze(vol2(256,:,:))],[1,1.04])
% figure,imshow([squeeze(vol1(:,256,:)) squeeze(vol2(:,256,:))],[1,1.04])
% figure,imshow([squeeze(vol1(:,:,256)) squeeze(vol2(:,:,256))],[1,1.04])

%E = [xhat, yhat, zhat, a, b, c, theta, phi, psi, mu, s]
% E1 = [0 0 0 6.9 9.2 9.0 0 0 0 2 1];

[xoff, dx, Nx] = deal(256, 0.05, 512);
[yoff, dy, Ny] = deal(250, dx, 500);

[zoff, dz, Nz] = deal(1, 1, 10);

% v(x,y,z) = myphantom3D(xoff,yoff,zoff,dx,dy,dz,nx,ny,nz,E)
v = myphantom3D(xoff,yoff,zoff,dx,dy,dz,Nx,Ny,Nz,E1);
figure
imagesc(squeeze(v(:,:,1)));
axis image

%% Q1
% g(u,v,lambda) = cbdata(uoff,voff,du,dv,Nu,Nv,Nlambda,R0,D,objects)

[uoff, du, Nu] = deal(256, 0.1, 512);
[voff, dv, Nv] = deal(250, du, 500);
Nlambda = 200;
R0 = 50;
D = 2*R0;

g = cbdata(uoff,voff,du,dv,Nu,Nv,Nlambda,R0,D,E1);
disp('Cone-beam data acquired.');
figure
imagesc(squeeze(g(:,:,1)));
axis image

% imshow(flipud(squeeze(g(:,:,2))),[]);

%% Q2
% b(x,y,z) = cbbpj(g, uoff, voff, du, dv, R0, D, xoff, yoff, zoff, dx, dy, dz, Nx, Ny, Nz)
b = cbbpj(g, uoff, voff, du, dv, R0, D, xoff, yoff, zoff, dx, dy, dz, Nx, Ny, Nz);
figure
imagesc(squeeze(b(:,:,1)));
axis image

%% Q3
% gF(u,v,lambda) = ramp(g,uoff,voff,du,dv,alpha,D)
gF = ramp(g,uoff,voff,du,dv,0.5,D);
bF = cbbpj(gF, uoff, voff, du, dv, R0, D, xoff, yoff, zoff, dx, dy, dz, Nx, Ny, Nz);
figure
imagesc(squeeze(bF(:,:,1)));
axis image