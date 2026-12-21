function q = ta45_empirical_quantile(y,p)
%TA45_EMPIRICAL_QUANTILE Linear-interpolated empirical quantile (type 7).
y=sort(double(y(:)));
if isempty(y)||any(p(:)<0)||any(p(:)>1), error('Data kosong atau p tidak valid.'); end
q=zeros(size(p)); n=numel(y);
for j=1:numel(p)
 h=1+(n-1)*p(j); lo=floor(h); hi=ceil(h);
 if lo==hi, q(j)=y(lo); else, q(j)=y(lo)+(h-lo)*(y(hi)-y(lo)); end
end
end
