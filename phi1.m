function y = phi1(A, b)
    % Calcola phi1(A)*b con phi1(z) = (e^z - 1)/z
    n = length(b);
    b = b(:);                        % assicura vettore colonna
    M = [A, b; zeros(1, n), 0];      % matrice aumentata (n+1)x(n+1)
    E = expm(M);
    y = E(1:n, end);                 % blocco in alto a destra
end