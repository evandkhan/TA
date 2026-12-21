function ta45_plot_diagnostics(y,fits,outDir)
%TA45_PLOT_DIAGNOSTICS Empirical survival and fitted survival comparison.
if ~isfolder(outDir), mkdir(outDir); end
y=sort(double(y(:))); n=numel(y); surv=(n-(1:n)'+0.5)/n;
fig=figure('Visible','off');
semilogy(y,surv,'k.','MarkerSize',5); hold on;
keys={'qweibull','qexp','weibull','exponential'};
labels={'q-Weibull','q-eksponensial','Weibull','Eksponensial'};
xg=logspace(log10(min(y)),log10(max(y)),500);
for j=1:4
 f=fits.(keys{j}); ls=qw_logsurv(xg,f.q,f.beta,f.eta);
 semilogy(xg,exp(ls),'LineWidth',1.5);
end
xlabel('Klaim (juta rupiah)'); ylabel('Survival');
title('Empirical dan fitted survival RITL'); legend([{'Empiris'},labels],'Location','southwest');
grid on; box on; saveas(fig,fullfile(outDir,'TA45_survival_empiris_vs_model.png')); close(fig);

fig=figure('Visible','off');
for j=1:4
 f=fits.(keys{j}); F=qw_cdf(xg,f.q,f.beta,f.eta);
 subplot(2,2,j); plot(xg,F,'LineWidth',1.5); hold on;
 [Femp,Xemp]=local_ecdf(y); plot(Xemp,Femp,'k.','MarkerSize',4);
 xlabel('Klaim (juta rupiah)'); ylabel('CDF'); title(labels{j}); grid on;
end
saveas(fig,fullfile(outDir,'TA45_cdf_empiris_vs_model.png')); close(fig);
end
function [F,X]=local_ecdf(y)
[X,~,g]=unique(y); c=accumarray(g,1); F=cumsum(c)/numel(y);
end
