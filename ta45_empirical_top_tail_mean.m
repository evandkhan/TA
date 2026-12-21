function m = ta45_empirical_top_tail_mean(y,p)
% Exact fractional-boundary empirical mean of the worst (1-p) fraction.
y=sort(double(y(:)),'descend');
if isempty(y) || p<=0 || p>=1, error('Data kosong atau p tidak valid.'); end
mass=(1-p)*numel(y); k=floor(mass); frac=mass-k;
total=sum(y(1:k));
if frac>0 && k<numel(y), total=total+frac*y(k+1); end
m=total/mass;
end
