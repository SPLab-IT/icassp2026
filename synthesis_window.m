function   s = synthesis_window(a,M,alpha)
% function s = synthesis_window(a,M,alpha)
%
% Defines a synthesis window, 's', given an analysis window, 'a',
% the hop-size 'M' and a real parameter 'alpha'.
%
% N = length(a) is the length of the analysis and synthesis windows.
% M : hop-size of the overlap-add method; overlaped samples is N-M.
%The synthesis window is:
% s = a.^(alpha-1)./a_tilde(n mod M), n=0:N-1
%where
% a_tilde(n) = sum(a(n:M:end).^alpha), n=0:M-1;  % of period M
%The window "a" is any of N samples assuming a_tilde(n)~=0, n=0:M-1 
%(NOLA condition).
%
% The combined action of the analysis and synthesis window:
%  w = a.*s  is COLA (Constant OverLap-Add) if 
%  sum(w(n:M:end))=1, n=1:M;
%
% See also iscola2(a.*s,N-M).
% If equal analysis and synthesis windows is desired, a=s=win, then use: 
% win = sqrt(a.*synthesis_window(a,M,alpha)); iscola2(win.*win,N-M)

%References:
% [Allen, 77] Allen, J. B. "Short Term Spectral Analysis, Synthesis, and Modification 
% by Discrete Fourier Transform." IEEE TASSP. Vol. 25, No 3, June 1977, pp. 235–238.
%
%[Sharpe, 2018] Bruce Sharpe, "Invertibility of Overlap-Add Processing", 
%https://gauss256.github.io/blog/cola.html
%
%[Smith, 2011] "Spectral Audio Signal Processing", Julius O. Smith III, 2011 
%https://ccrma.stanford.edu/~jos/sasp/


if ~isvector(a), error('The window must be a vector'); end
N=length(a);
if M>N || M<=0, error('M must be 1:N'); end  % holes in the analysis-synthesis method means not COLA.
if M==N
	a_tilde=a;
	s=1./a_tilde;
	return;
end
col=iscolumn(a);
if col, a=a'; end % now a is a row

n=0:N-1;
nmodM=rem(n,M)+1;

if abs(alpha)<inf
	a_tilde=zeros(1,M);
	for m=1:M
		a_tilde(m) = sum(a(m:M:end).^alpha);
	end
	s = a.^(alpha-1)./a_tilde(nmodM);
else %alpha==inf or alpha==-inf
	m=0:M-1;
	r = floor((N-1-m)/M) + 1;
	if alpha==inf
		seqs = zeros(r(1),M);
	else  % alfa==-inf
		seqs = (max(a)+1)*ones(r(1),M);
	end
	for m=1:M
		seqs(1:r(m),m) = a(m:M:end)';
	end
	z = seqs(:,nmodM)./a;
	s=zeros(1,N);
	if alpha==inf
		tf = all(z<=1);
	else % alfa==-inf
		tf = all(z>=1);
	end
	s(tf) = 1./(a(tf).*sum(z(:,tf)==1));
end
if any(isnan(s))
	warning('Nola condition is violated: window with NaNs')
end
if col
	s=s';
end
