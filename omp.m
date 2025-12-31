function x = omp(A, b, Kmax)
    [~, n] = size(A); r = b; S = []; x = zeros(n,1);
    for k = 1:Kmax
        c = A'*r; [~, j] = max(abs(c));
        if any(S==j), break; end
        S = [S,j]; xS = A(:,S)\b;
        r = b - A(:,S)*xS;
        if norm(r)<1e-6, break; end
    end
    if ~isempty(S), x(S)=xS; end
end
