function GraficoOrdineSpaziale(diffs_spazio, a, b, color)

Ns  = [11 21 41 81 161];
h   = (b - a) ./ (Ns - 1);

figure
loglog(h, diffs_spazio, 's-', 'Color', color, 'LineWidth',2, 'MarkerSize',7, 'DisplayName','Errore misurato')
hold on
ref = diffs_spazio(1) * (h/h(1)).^2;                     % retta di pendenza 2
loglog(h, ref, 'k--', 'LineWidth',1.5, 'DisplayName','Pendenza 2 (rif.)')
xlabel('Passo spaziale  h')
ylabel('$\|u_h - u_{h/2}\|_\infty$', 'Interpreter','latex')
title('Convergenza spaziale — O(h^2)')
legend('Location','northwest'), grid on
hold off