function z = soft_threshold(v, tau)
    z = sign(v).*max(abs(v)-tau,0);
end