function   tf = iscola2(win,noverlap)
% function tf = iscola2(win,noverlap)
%ISCOLA: True for constant overlap-add compliance.
%   tf = ISCOLA2(win,noverlap) checks that the specified combined 
%   analysis and syntesis window, win, and overlap satisfy the 
%   Constant Overlap-Add (COLA) condition: the overlap-add of the
%   window must be  constant.
%   NOVERLAP specifies an integer number of samples of overlap
%   between adjoining segments.
%Examples of COLA windows:
%iscola2([3,3],2-2), iscola2(ones(1,100),100-5)
%iscola2([1,2,1],3-2), iscola2([1,1,1,2,1],5-2)
%iscola2([1,1,1,1,0],5-2), iscola2([1,0,1,0,1],5-3)
%
% See also: synthesis_window

%References:
%[Matlab], https://www.mathworks.com/help/signal/ref/iscola.html
%[Allen, 77] Allen, J. B. "Short Term Spectral Analysis, Synthesis, and Modification 
% by Discrete Fourier Transform." IEEE TASSP. Vol. 25, No 3, June 1977, pp. 235–238.
%[Sharpe, 2018] Bruce Sharpe, "Invertibility of Overlap-Add Processing", 
%https://gauss256.github.io/blog/cola.html
%[Smith, 2011] "Spectral Audio Signal Processing", Julius O. Smith III, 2011 
%https://ccrma.stanford.edu/~jos/sasp/

narginchk(2,3);
if numel(noverlap)~=1
	error('NOVERLAP shoud be a scalar.')
end
win=win(:); 
N = length(win);
M = N - noverlap; %hop-size
if M>N, tf = false; return; end  % holes in the analysis-synthesis method means not COLA.
if M<=0, error('Hop-size can''t be zero or negative'); end

w_tilde = zeros(M,1,class(win)); %periodic signal of period M that should be constant.
for n=1:M
	w_tilde(n) = sum(win(n:M:end)); %overlap-add 
end
w_tilde = w_tilde/w_tilde(1); %normalize w_tilde. For COLA equals 1. 
nsumTotal = floor((N-1)/M)+1; %max number of sums in computing w_tilde. 
%The actual values are: floor((N-1-n)/M)+1, n=0:M-1, and is maximum when n=0.

tf = all( abs(w_tilde - 1) < nsumTotal*eps(class(win)) );
