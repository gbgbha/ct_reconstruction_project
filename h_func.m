function out = h_func(u,alpha,du)
t1 = pi*u./du;
t2 = pi*u./du + pi;
t3 = pi*u./du - pi;
out = (alpha*r_func(t1) + 0.5*(1 - alpha)*(r_func(t2) + r_func(t3)))/(2*du^2);
end