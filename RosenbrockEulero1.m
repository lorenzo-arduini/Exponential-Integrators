function u = RosenbrockEulero1(t, x, delta_t, delta_x, phi0, f, u0, u1, eps)

m = length(t); % Numero di colonne
n = length(x); %Numero di righe

u = zeros(n,m); %Soluzione approssimata
A = eps*(1/delta_x)^2 * (-diag(2*ones(n-2,1)) + diag(ones(n-3,1), 1) + diag(ones(n-3,1),-1));


% Condizioni iniziali
u(:,1) = phi0(x)';
u(1,:) = u0;
u(n,:) = u1;
x_int = x(2:end-1)';
    

J = @(v,x) A + diag(1 - 3*(v+x).^2); %Jacobiana calcolata (esatta)

for k=1:(m-1)
    y = u(2:end-1,k); %Nodi interni della k-esima colonna
    fn = A*y + f(y,x_int);
    Jn = J(y, x_int);
    u(2:end-1,k+1) = u(2:end-1,k) + delta_t * phi1(delta_t*Jn, fn);
end

% Utilizzo la funzione phi1 perche sto facendo il prodotto funzione matrice
% per vettore, mentre in ETD1 calcolo una sola volta expm.