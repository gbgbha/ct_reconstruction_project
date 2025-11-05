% function out = cbdata(uoff,voff,du,dv,Nu,Nv,Nlambda,R0,D,E)
%uoff: offset in u, e.g. 200
%voff: offset in v, e.g. 200
%du: resolution in u, e.g. 0.5
%dv: resolution in v, e.g. 0.5
%Nu: number of sample points for u, e.g. 400
%Nv: number of sample points for v, e.g. 400
%Nlambda: number of sample points for lambda
%R0: Distance from emitter to cylinder axis (constant)
%D:  Distance from emitter to detector array (constant)
%E:  Ellipsoid data

%E = [xhat, yhat, zhat, a, b, c, theta, phi, psi, mu, s]

%% Function here
function out = cbdata(uoff,voff,du,dv,Nu,Nv,Nlambda,R0,D,objects)
Ne = size(objects,1); % number of objects
out = zeros(Nu,Nv,Nlambda); % 3D array
% out2 = zeros(Nv,Nu,Nlambda);

dlambda = 2*pi/Nlambda;
lambdas = dlambda*(0:(Nlambda-1));

u = ((0:(Nu-1)) - uoff)*du;
v = ((0:(Nv-1)) - voff)*dv;
[U,V] = ndgrid(u,v); % work better with ndgrid

% g = zeros(Nu,Nv,Nlambda);
%% Preparing ellipsoid data
for i = 1:Nlambda
    lambda = lambdas(i);
    a_vec =  [R0*cos(lambda); R0*sin(lambda); 0];
    eU = [-sin(lambda); cos(lambda); 0];
    eV = [0; 0; 1];
    eW = [cos(lambda); sin(lambda); 0];
    tmp0 = 1./sqrt(U.^2 + V.^2 + D^2);
    alphaX = tmp0.*(U*eU(1) + V*eV(1) - D*eW(1));
    alphaY = tmp0.*(U*eU(2) + V*eV(2) - D*eW(2));
    alphaZ = tmp0.*(U*eU(3) + V*eV(3) - D*eW(3));

    tmp1 = zeros(Nu,Nv);
    for k = 1:Ne
        %read the object
        e = objects(k,:); % a single object from the list of objects
        [xhat, yhat, zhat] = deal(e(1),e(2),e(3));
        [a, b, c] = deal(e(4), e(5), e(6));
        [theta, phi, psi] = deal(deg2rad(e(7)),deg2rad(e(8)),deg2rad(e(9)));
        mu = e(10);
        s = e(11);

        %format the object
        if (s == 1)
            A = diag([1/a^2, 1/b^2, 1/c^2]);
        else
            A = diag([1/a^2, 1/b^2, 0]);
        end
        e1 = [cos(theta)*cos(phi); cos(theta)*sin(phi); -sin(theta)];
        e2 = [-sin(phi); cos(phi); 0];
        n1 = cos(psi)*e1+sin(psi)*e2;
        n2 = -sin(psi)*e1+cos(psi)*e2;
        n3 = [cos(phi)*sin(theta); sin(phi)*sin(theta); cos(theta)];
        Q = [n1 n2 n3]';
        EE = Q'*A*Q;
        
        % Preparing CT data
        ahat = a_vec - [xhat; yhat; zhat];
        v = EE*ahat; % vector 3x1

        eta0 = EE(1,1)*alphaX.^2 + EE(2,2)*alphaY.^2 + EE(3,3)*alphaZ.^2 ...
            + (EE(1,2) + EE(2,1))*alphaX.*alphaY ...
            + (EE(2,3) + EE(3,2))*alphaY.*alphaZ ...
            + (EE(3,1) + EE(1,3))*alphaZ.*alphaX; % matrix Nv x Nu
        eta1 = alphaX*v(1) + alphaY*v(2) + alphaZ*v(3); % matrix Nv x Nu
        eta2 = ahat'*v - 1; % scalar
        
        delta = eta1.^2 - eta0*eta2;
        mask = delta >= 0;
        tmp2 = zeros(Nu,Nv);
        tmp2(mask) = 2*mu*sqrt(delta(mask))./eta0(mask);
        tmp1 = tmp1 + tmp2;
    end
    
    out(:,:,i) = tmp1;
end

% out = out2;
end