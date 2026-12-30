function [diffs, ordini] = OrdineConvSpazio(a, b, T, phi0, f, eps, metodo)

    M = 4000;     
    t = linspace(0, T, M);
    delta_t = T/(M-1);

    Ns = [11 21 41 81 161 321];

    sols = cell(numel(Ns),1);
    xs   = cell(numel(Ns),1);
    for i = 1:numel(Ns)
        N = Ns(i);
        x = linspace(a, b, N);
        delta_x = (b-a)/(N-1);
        u0 = zeros(1,M);
        u1 = zeros(1,M);
        U  = metodo(t, x, delta_t, delta_x, phi0, f, u0, u1, eps);
        sols{i} = U(:,end);       % soluzione a t = T (vettore lungo N)
        xs{i}   = x;
    end

    % Differenze: confronto la griglia i con la i+1 sui NODI COMUNI
    diffs = zeros(numel(Ns)-1, 1);
    for i = 1:numel(Ns)-1
        u_grossa = sols{i};              % lunghezza N_i
        u_fine   = sols{i+1};            % lunghezza N_{i+1} = 2*N_i - 1
        u_fine_sui_grossi = u_fine(1:2:end);   % un punto sì e uno no
        diffs(i) = max(abs(u_grossa - u_fine_sui_grossi));
    end

    % Ordini: rapporto di differenze consecutive
    ordini = log2(diffs(1:end-1) ./ diffs(2:end));

    % Tabella
    fprintf('\n%-8s %-14s %-10s\n', 'N', 'Differenza', 'Ordine');
    fprintf('%s\n', repmat('-', 1, 34));
    for i = 1:numel(diffs)
        if i <= numel(ordini)
            fprintf('%-8d %-14.4e %-10.4f\n', Ns(i), diffs(i), ordini(i));
        else
            fprintf('%-8d %-14.4e %-10s\n', Ns(i), diffs(i), '--');
        end
    end
end