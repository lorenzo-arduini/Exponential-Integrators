function u = EuleroExp(t, x, delta_t, delta_x, phi0, f, u0, u1, eps)

m = length(t); % Numero di colonne
n = length(x); %Numero di righe

u = zeros(n,m); %Soluzione approssimata
A = eps*(1/delta_x)^2 * (-diag(2*ones(n-2,1)) + diag(ones(n-3,1), 1) + diag(ones(n-3,1),-1));
[L,Umat,P] = lu(A);
M = expm(delta_t*A)-eye(n-2);
u(:,1) = phi0(x)';
u(1,:) = u0; % Condizioni iniziali
u(n,:) = u1;
x_int = x(2:end-1)';


for k=1:(m-1)
    y = u(2:end-1,k); %Nodi interni della k-esima colonna
    c = (A*y+f(y, x_int));
    b = Umat \ (L \ (P*c)); 
    u(2:end-1,k+1) = y + M*b;
end
