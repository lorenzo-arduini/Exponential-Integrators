function ConfrontoLavoroPrecisione(a, b, T, phi0, f, eps)
% CONFRONTOLAVOROPRECISIONE
% Confronto tra Eulero esponenziale e Rosenbrock-Eulero.
%
% Produce due grafici:
%   (1) convergenza sovrapposta: errore vs passo temporale k
%   (2) lavoro-precisione:       errore vs tempo CPU
%
% L'errore e' misurato rispetto a una soluzione di riferimento calcolata
% con Rosenbrock-Eulero a passo molto piccolo (metodo di ordine 2).
% Il costo e' il tempo CPU, stimato come minimo su piu' ripetizioni per
% ridurre il rumore di misura.

    % --- Griglia spaziale: FISSA e fine (isola l'errore temporale) ---
    N = 400;
    x = linspace(a, b, N);
    delta_x = (b - a) / (N - 1);

    % --- Soluzione di riferimento: Rosenbrock, passo molto piccolo ---
    % M_ref va scelto molto piu' grande del piu' fine tra gli Ms testati,
    % cosi' l'errore del riferimento e' trascurabile rispetto a quelli
    % misurati. Se i punti piu' fini di Rosenbrock "piegano" verso il
    % basso, aumentare M_ref (artefatto di auto-riferimento).
    M_ref = 20480;
    fprintf('Calcolo soluzione di riferimento (M_ref = %d)...\n', M_ref);
    t_ref  = linspace(0, T, M_ref);
    dt_ref = T / (M_ref - 1);
    z_ref  = zeros(1, M_ref);
    U_ref  = RosenbrockEulero1(t_ref, x, dt_ref, delta_x, phi0, f, z_ref, z_ref, eps);
    u_ref  = U_ref(:, end);
    fprintf('Riferimento calcolato.\n\n');

    % --- Configurazioni testate (k dimezzato a ogni step) ---
    Ms   = [20 40 80 160 320 640 1280 2560];
    nrep = 5;                       % ripetizioni per il timing

    metodi = {@EuleroExp, @RosenbrockEulero1};
    nomi   = {'EuleroExp', 'Rosenbrock-Eulero'};

    err = zeros(numel(Ms), 2);      % errore rispetto al riferimento
    cpu = zeros(numel(Ms), 2);      % tempo CPU [s]
    nmf = zeros(numel(Ms), 2);      % n. valutazioni di funzione di matrice

    for mm = 1:2
        metodo = metodi{mm};
        fprintf('--- %s ---\n', nomi{mm});
        fprintf('%-8s %-14s %-12s\n', 'M', 'Errore', 'CPU [s]');
        for i = 1:numel(Ms)
            M  = Ms(i);
            t  = linspace(0, T, M);
            dt = T / (M - 1);
            z0 = zeros(1, M);
            z1 = zeros(1, M);

            % warm-up: la prima esecuzione include allocazione/JIT, si scarta
            U = metodo(t, x, dt, delta_x, phi0, f, z0, z1, eps);
            
            % timing: minimo su nrep esecuzioni (meno contaminato dal jitter)
            best = inf;
            for r = 1:nrep
                tstart = tic;
                U = metodo(t, x, dt, delta_x, phi0, f, z0, z1, eps);
                best = min(best, toc(tstart));
            end
            
            cpu(i, mm) = best;
            err(i, mm) = max(abs(U(:, end) - u_ref));   % norma infinito

            % costo surrogato indipendente dalla macchina:
            % n. di valutazioni di funzione di matrice (expm / phi1).
            % ETD1 calcola expm una sola volta; Rosenbrock una per passo.
            if mm == 1
                nmf(i, mm) = 1;
            else
                nmf(i, mm) = M - 1;
            end

            fprintf('%-8d %-14.4e %-12.4e\n', M, err(i, mm), cpu(i, mm));
        end
        fprintf('\n');
    end

    % --- Palette (coerente con GraficoOrdineTemporale) ---
    c1 = [0.20 0.40 0.64];   % blu ottanio  -> EuleroExp
    c2 = [0.80 0.47 0.20];   % arancione    -> Rosenbrock

    k = T ./ (Ms - 1);       % passo temporale per ciascun M

    % --- Grafico 1: convergenza sovrapposta (errore vs k) ---
    figure;
    loglog(k, err(:,1), 'o-', 'Color', c1, 'LineWidth', 1.5, 'MarkerFaceColor', c1, 'DisplayName', 'EuleroExp'); hold on
    loglog(k, err(:,2), 's-', 'Color', c2, 'LineWidth', 1.5, 'MarkerFaceColor', c2, 'DisplayName', 'Rosenbrock-Eulero');
    % rette di riferimento a pendenza 1 e 2
    loglog(k, err(1,1) * (k / k(1)).^1, '--', 'Color', c1, 'HandleVisibility', 'off');
    loglog(k, err(1,2) * (k / k(1)).^2, '--', 'Color', c2, 'HandleVisibility', 'off');
    xlabel('Passo temporale $k$', 'Interpreter', 'latex', 'FontSize', 18);
    ylabel('$\|u_M - u_{\mathrm{ref}}\|_\infty$', 'Interpreter', 'latex', 'FontSize', 18);
    title('Convergenza a confronto', 'Interpreter', 'latex', 'FontSize', 18);
    legend('Location', 'southeast', 'Interpreter', 'latex', 'FontSize', 15);
    grid on; axis tight
    exportgraphics(gcf, 'ConfrontoConvergenza.pdf', 'ContentType', 'vector');

    % --- Grafico 2: lavoro-precisione (errore vs tempo CPU) ---
    % Piu' in basso a sinistra = piu' efficiente (basso errore, basso costo).
    figure;
    loglog(cpu(:,1), err(:,1), 'o-', 'Color', c1, 'LineWidth', 1.5, 'MarkerFaceColor', c1, 'DisplayName', 'EuleroExp'); hold on
    loglog(cpu(:,2), err(:,2), 's-', 'Color', c2, 'LineWidth', 1.5, 'MarkerFaceColor', c2, 'DisplayName', 'Rosenbrock-Eulero');
    xlabel('Tempo CPU [s]', 'Interpreter', 'latex', 'FontSize', 18);
    ylabel('$\|u_M - u_{\mathrm{ref}}\|_\infty$', 'Interpreter', 'latex', 'FontSize', 18);
    title('Diagramma lavoro-precisione', 'Interpreter', 'latex', 'FontSize', 18);
    legend('Location', 'southwest', 'Interpreter', 'latex', 'FontSize', 15);
    grid on; axis tight
    ax = gca; ax.FontSize = 16;
    exportgraphics(gcf, 'ConfrontoAccuratezzaLavoro.pdf', 'ContentType', 'vector');
end