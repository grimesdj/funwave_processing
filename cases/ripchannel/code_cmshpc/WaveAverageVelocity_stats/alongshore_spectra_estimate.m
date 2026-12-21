function [S,ky] = alongshore_spectra_estimate(info,in,varargin)
%ALONGSHORE_SPECTRA_ESTIMATE_RS One-sided alongshore spatial PSD.
%   [S,ky] = alongshore_spectra_estimate_RS(info,in)
%   Rows of "in" are alongshore samples; columns are x locations or snapshots.
%   Uses a periodic, unwindowed FFT and physical PSD normalization:
%       integral(S dky) = alongshore mean-square (Parseval).
%   ky is cycles/m. S has units input^2*m.
%
% Optional name/value:
%   'SmoothBins' (default 1; 1 disables smoothing)
%   'RemoveMean' (default true; does not retain the k=0 component)
%   'DropDuplicateEndpoint' (default true when info.Ly is available)

p=inputParser;
addParameter(p,'SmoothBins',1,@(x)isnumeric(x)&&isscalar(x)&&x>=1);
addParameter(p,'RemoveMean',true,@(x)islogical(x)||ismember(x,[0 1]));
addParameter(p,'DropDuplicateEndpoint',true,@(x)islogical(x)||ismember(x,[0 1]));
parse(p,varargin{:}); opt=p.Results;

dy=double(info.dy);
A=double(in);
if isvector(A), A=A(:); end
if isfield(info,'Ly') && opt.DropDuplicateEndpoint && size(A,1)>3
    if abs((size(A,1)-1)*dy-double(info.Ly)) < 0.51*dy
        A(end,:)=[];
    end
end
N=size(A,1);
if N<2, error('At least two alongshore samples are required.'); end
if opt.RemoveMean, A=A-mean(A,1,'omitnan'); end
A=fillmissing(A,'constant',0);
F=fft(A,[],1);
nf=floor(N/2)+1;
S=abs(F(1:nf,:)).^2*(dy/N);
if mod(N,2)==0
    if nf>2, S(2:end-1,:)=2*S(2:end-1,:); end
else
    if nf>1, S(2:end,:)=2*S(2:end,:); end
end
ky=(0:nf-1)'/(N*dy);
if opt.SmoothBins>1
    w=ones(opt.SmoothBins,1)/opt.SmoothBins;
    S=conv2(S,w,'same');
end
end
