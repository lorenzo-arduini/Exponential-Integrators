function GraficoOrdineTemporale(diffs_tempo, T, pendenza, color)

Ms  = [20 40 80 160 320 640 1280];
k   = T ./ (Ms - 1);

figure
loglog(k, diffs_tempo, 'o-', 'Color', color, 'LineWidth',2, 'MarkerSize',7, 'DisplayName','Errore misurato')
hold on
ref = diffs_tempo(1) * (k/k(1)).^pendenza;                     % retta di pendenza 1
loglog(k, ref, 'k--', 'LineWidth',1.5, 'DisplayName',sprintf('Pendenza {%d} (rif.)', pendenza))
xlabel('Passo temporale  k', 'FontSize',18)
ylabel('$\|u_k - u_{k/2}\|_\infty$', 'Interpreter','latex', 'FontSize',18)
if pendenza ~= 1
    title(sprintf('Convergenza temporale — O(k^{%d})', pendenza))
else    
    title('Convergenza temporale - O(k)', 'FontSize',18)
end
legend('Location','northwest', 'FontSize', 15), grid on
ax = gca;
ax.FontSize = 16;
exportgraphics(gcf, sprintf('OrdineTemporale_%d.pdf', pendenza), 'ContentType','vector')
hold off