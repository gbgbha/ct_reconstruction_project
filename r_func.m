function out = r_func(t)
out = zeros(size(t));
for k = 1:length(t)
    tk = t(k);
    if tk == 0
        out(k) = 0.5;
    else
        out(k) = sin(tk)/tk + (cos(tk) - 1)/tk^2;
    end
end
end