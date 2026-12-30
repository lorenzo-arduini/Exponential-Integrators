% Equazione di Allen-Cahn

format short e; format compact;
close all; clear

% Intervallo temporale
T = 3;
M = 100; % Numero di nodi temporali
t = linspace(0,T,M); % Nodi temporali
delta_t = T/(M-1); % Passo temporale

%Intervallo spaziale
a = -1; b = 1;
N = 100; % Numero di nodi spaziali
x = linspace(a,b,N); % Nodi spaziali
delta_x = (b-a)/(N-1); % Passo spaziale

eps = 0.01; % Parametro dell'equazione

% Condizioni iniziali
phi0 = @(x) 0.53*x + 0.47*sin(-3*pi*x/2) - x;
f = @(v, x) (v+x)-(v+x).^3;


%Condizioni sul bordo di Dirichlet
u0 = zeros(1,M); 
u1 = zeros(1,M); 

tic
U_etd1 = EuleroExp(t, x, delta_t, delta_x, phi0, f, u0, u1, eps);
tempo_ETD1 = toc;
tic
U_re = RosenbrockEulero1(t, x, delta_t, delta_x, phi0, f, u0, u1, eps);
tempo_re = toc;
fprintf('Tempo impiegato da Eulero esponenziale: %.4e s\n', tempo_ETD1)
fprintf('Tempo impiegato da Rosenbrock Eulero: %.4e s\n', tempo_re)


% Grafico soluzione ETD1
figure(1)
surf(t, x, U_etd1, 'EdgeColor','none')
title('Allen Cahn equation $\frac{\partial u}{\partial t} = \varepsilon\frac{\partial ^2 u}{\partial x^2} + (u + x) - (u + x)^3 $', 'Interpreter', 'LaTex', 'FontSize',18);
xlabel('Tempo', 'FontSize',18)
ylabel('Spazio', 'FontSize',18)
ax = gca; ax.FontSize = 16;

%Grafico soluzione RosenbrockEulero
figure(2)
surf(t, x, U_re, 'EdgeColor','none')
title('Allen Cahn equation $\frac{\partial u}{\partial t} = \varepsilon\frac{\partial ^2 u}{\partial x^2} + (u + x) - (u + x)^3 $', 'Interpreter', 'LaTex', 'FontSize',18);
xlabel('Tempo', 'FontSize',18)
ylabel('Spazio', 'FontSize',18)
ax = gca; ax.FontSize = 16;


% Grafico evoluzione nel tempo
figure(3)
plot(x, U_etd1(:, 1), 'r', 'DisplayName', 'Condizione iniziale $\varphi_0$', 'LineWidth', 2)
legend('-DynamicLegend','Interpreter', 'latex', 'FontSize',15)
hold on
plot(x, U_etd1(:,end), 'b', 'DisplayName', ['t finale: t = ', num2str(t(end))], 'LineWidth', 2)
title('Evoluzione nel tempo', 'Interpreter','latex', 'FontSize',18)
hold on
for j=floor(M/10):floor(M/10):M-1
    plot(x, U_etd1(:,j), 'HandleVisibility','off') 
end
xlabel('Spazio', 'FontSize',18)
ylabel('$u(x,t)$', 'Interpreter','latex', 'FontSize',18)
ax = gca; ax.FontSize = 16;


% Calcolo ordine di convergenza dei metodi 

[diffs_tempo_etd1, ordini_tempo_etd1] = OrdineConvTemporale(a, b, T, phi0, f, eps, @EuleroExp);
[diffs_spazio_etd1, ordini_spazio_etd1] = OrdineConvSpazio(a, b, T, phi0, f, eps, @EuleroExp);
[diffs_tempo_re, ordini_tempo_re] = OrdineConvTemporale(a, b, T, phi0, f, eps, @RosenbrockEulero1);
%[diffs_spazio_re, ordini_spazio_re] = OrdineConvSpazio(a, b, T, phi0, f, eps, @RosenbrockEulero1);
% Non necessaria perche uguale a quella per ETD1 (soluzioni identiche)

% Grafico ordine di convergenza (temporale e spaziale)

c1 = [0.20 0.40 0.64];   % blu ottanio
c2 = [0.80 0.47 0.20];   % arancione bruciato
c3 = [0.40 0.60 0.35];   % verde salvia

GraficoOrdineTemporale(diffs_tempo_etd1, T, 1, c1)
%GraficoOrdineSpaziale(diffs_spazio_etd1, a, b, c2)
GraficoOrdineTemporale(diffs_tempo_re, T, 2, c3)
%GraficoOrdineSpaziale(diffs_spazio_re, a, b)

ConfrontoLavoroPrecisione(a, b, T, phi0, f, eps)