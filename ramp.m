function out = ramp(g,uoff,voff,du,dv,alpha,D)
gF = zeros(size(g)); % size(G) = (Nu,Nv,Nlambda)
gW = gF; % initialize gW
Nu = size(g,1);
Nv = size(g,2);

M = pow2(ceil(log2(2*Nu)));
Y = zeros(M,Nv);
x = zeros(M,1);

x1 = (0:1:Nu-1)';
x2 = flip(-(1:1:Nu-1))';

x(1:Nu) = x1;
x(((end-(Nu-2)):end)) = x2;
X = h_func(x*du,alpha,du);
% X(((end-(Nu+2)):end)) % test

X_hat = fft(X);

u = ((0:(Nu-1)) - uoff)*du;
v = ((0:(Nv-1)) - voff)*dv;

[U,V] = ndgrid(u,v);
for m = 1:size(g,3) % loop through lambda
    gW(:,:,m) = D*g(:,:,m)./sqrt(U.^2 + V.^2 + D^2);
    Y(1:Nu,:) = gW(:,:,m);
    Y_hat = fft(Y,[],1);
    Z_hat = X_hat.*Y_hat;
    Z = ifft(Z_hat,[],1);
    %     Y = [gW(:,k,m); pad_y];
    gF(:,:,m) = Z(1:Nu,:);
end
out = gF;
end