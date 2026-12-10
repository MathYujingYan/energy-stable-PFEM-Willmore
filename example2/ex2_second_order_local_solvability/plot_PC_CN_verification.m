function plot_PC_CN_verification(resultsAll,opts)
% Plot the actual nonlinear function, not a quartic surrogate.
for i=1:numel(resultsAll)
    r=resultsAll{i};
    for j=1:numel(r.snapshots)
        s=r.snapshots{j}; D=s.D; S=s.check;
        F=@(q) auxiliary_evaluate_PC_CN(q,D);
        fig=figure('Color','w','Visible',opts.visible,'Position',[100,100,1100,440]);
        subplot(1,2,1);
        x=linspace(opts.fullWindow(1),opts.fullWindow(2),1001);
        plot(x,F(x),'b-','LineWidth',1.5); hold on; yline(0,'k:');
        plot(s.q,F(s.q),'ro','MarkerFaceColor','r');
        grid on; xlabel('q'); ylabel('F_m^{(2)}(q)');
        title(sprintf('dt=%g, m=%d, t=%g',r.dt,s.m,s.time));
        subplot(1,2,2);
        width=1e-5;
        if isfinite(S.rho), width=max(width,1.25*S.rho); end
        x=linspace(1-width,1+width,401);
        plot(x,F(x),'b-','LineWidth',1.5); hold on; yline(0,'k:');
        plot(s.q,F(s.q),'ro','MarkerFaceColor','r');
        if isfinite(S.rho)
            xline(S.left,'k--'); xline(S.right,'k--');
        end
        grid on; xlabel('q'); ylabel('F_m^{(2)}(q)');
        title(sprintf('2 delta L_{upper}/sigma^2 = %.3g; test = %d',S.condition,S.conditionHolds));
        finish(fig,sprintf('F_dt_%g_m_%d',r.dt,s.m),opts);
    end
end
fig=figure('Color','w','Visible',opts.visible,'Position',[100,100,900,550]);
hold on;
for i=1:numel(resultsAll)
    r=resultsAll{i};
    plot(r.time,r.Q,'LineWidth',1.8,'DisplayName',sprintf('dt=%g',r.dt));
end
yline(1,'k--','HandleVisibility','off'); grid on; box on;
xlabel('t'); ylabel('Q'); legend('show','Location','best');
title('PC-CN auxiliary variable (first two steps: Richardson startup)');
finish(fig,'Q_different_dt',opts);
fig=figure('Color','w','Visible',opts.visible,'Position',[100,100,900,550]);
hold on;
for i=1:numel(resultsAll)
    r=resultsAll{i};
    semilogy(r.checks.time,max(r.checks.condition,realmin), ...
        'LineWidth',1.8,'DisplayName',sprintf('dt=%g',r.dt));
end
set(gca,'YScale','log');
yline(0.5,'k--','DisplayName','Theorem threshold 1/2');
grid on; box on; xlabel('t'); ylabel('2 delta L_{upper}/sigma^2');
legend('show','Location','best');
finish(fig,'theorem_condition_different_dt',opts);
end

function finish(fig,name,opts)
if opts.saveResults
    exportgraphics(fig,fullfile(opts.outputDir,[name,'.png']),'Resolution',160);
    exportgraphics(fig,fullfile(opts.outputDir,[name,'.pdf']),'ContentType','vector');
end
if strcmpi(opts.visible,'off'), close(fig); end
end
