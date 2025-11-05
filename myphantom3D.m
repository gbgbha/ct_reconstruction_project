%function [vol] = myphantom3D(xoff,yoff,zoff,dx,dy,dz,nx,ny,nz,E)
%E = [xhat, yhat, zhat, a, b, c, theta, phi, psi, mu, s]

%vol is a 3D matrix defined with the following convention: vol[y,x,z]

function [vol] = myphantom3D(xoff,yoff,zoff,dx,dy,dz,nx,ny,nz,E)

%create matrices with elements identifying the x, y and z
%coordinate of pixels

ox=ones(nx,1);
oy=ones(ny,1);
xcoord=-xoff*dx+(0:nx-1)*dx;
xc=oy*xcoord;
ycoord=-yoff*dy+(0:ny-1)*dy;
yc=(ox*ycoord)';

zcoord=-zoff*dz+(0:nz-1)*dz;

%initialize the volume
vol=zeros(ny,nx,nz);

for k=1:length(E(:,1)) 

    %read the object
    xhat=E(k,1);
    yhat=E(k,2);
    zhat=E(k,3);
    a=E(k,4);
    b=E(k,5);
    c=E(k,6);
    theta=E(k,7)*pi/180;
    phi=E(k,8)*pi/180;
    psi=E(k,9)*pi/180;
    mu=E(k,10);
    s=E(k,11);

    %format the object
    if (s == 1) 
        A=diag([1/a^2, 1/b^2, 1/c^2]);
    else
        A=diag([1/a^2, 1/b^2, 0]);
    end
    e1=[cos(theta)*cos(phi); cos(theta)*sin(phi); -sin(theta)];
    e2=[-sin(phi); cos(phi); 0];
    n1= cos(psi)*e1+sin(psi)*e2;
    n2=-sin(psi)*e1+cos(psi)*e2;
    n3=[cos(phi)*sin(theta); sin(phi)*sin(theta); cos(theta)];
    Q=[n1 n2 n3]';
    EE=Q'*A*Q;
    
    %evaluate contribution to image
    
    for iz=1:nz
      zc=zcoord(iz);  
      test1=EE(1,1)*(xc-xhat).^2+2*EE(1,2)*(xc-xhat).*(yc-yhat) ...
              +EE(2,2)*(yc-yhat).^2+2*EE(1,3)*(xc-xhat).*(zc-zhat) ...
              +EE(3,3)*(zc-zhat).^2+2*EE(2,3)*(yc-yhat).*(zc-zhat);          
      slice=zeros(size(xc));
      if (s == 1) 
          slice(test1 < 1)=mu;
      else
          test2=abs((xc-xhat)*n3(1)+(yc-yhat)*n3(2)+(zc-zhat)*n3(3));
          slice(test1 < 1 & test2 < c)=mu;
      end
      vol(:,:,iz)=vol(:,:,iz)+slice;
    end
    
end
