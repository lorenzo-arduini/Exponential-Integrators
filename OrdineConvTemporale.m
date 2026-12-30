function [diffs, ordini] = OrdineConvTemporale(a, b, T, phi0, f, eps, metodo)

N  = 400;                          % spazio fisso e fine
x = linspace(a,b,N);
delta_x = (b-a)/(N-1);
Ms = [20 40 80 160 320 640 1280 2560];       % k dimezzato a ogni step

sols = cell(numel(Ms),1);
for i = 1:numel(Ms)
    M = Ms(i);
    t = linspace(0,T,M);
    delta_t = T/(M-1);
    u0 = zeros(1,M); 
    u1 = zeros(1,M); 
    U  = metodo(t, x, delta_t, delta_x, phi0, f, u0, u1, eps);
    sols{i} = U(:,end);            % soluzione a t = T
end

% Differenze tra griglie consecutive
diffs = zeros(numel(Ms)-1,1);
for i = 1:numel(Ms)-1
    diffs(i) = max(abs(sols{i} - sols{i+1}));   % norma infinito
end

% Ordini: rapporto di differenze consecutive
ordini = log2(diffs(1:end-1) ./ diffs(2:end));

fprintf('\n%-8s %-14s %-10s\n', 'M', 'Differenza', 'Ordine');
fprintf('%s\n', repmat('-', 1, 34));
for i = 1:numel(diffs)
    if i <= numel(ordini)
        fprintf('%-8d %-14.4e %-10.4f\n', Ms(i), diffs(i), ordini(i));
    else
        fprintf('%-8d %-14.4e %-10s\n', Ms(i), diffs(i), '--');
    end
end