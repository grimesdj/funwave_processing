function [Pxx,f] = compute_spectra(A,dt,nf)
%
% USAGE: [Pxx,f] = compute_spectra(A,dt,nf)
%
% One-sided PSD of columns of a real-valued array.
%
% INPUTS:
%   A   - Nt x Nx array (time x space)
%   dt  - Sampling interval [s]
%   nf  - number of neighboring frequencies to average    
%
% OUTPUTS:
%   Pxx - Nf x Nx one-sided power spectral density
%   f   - Nf x 1 frequency vector [Hz]
%
% PSD units: [units of A]^2 / Hz

Nt = size(A,1);
Fs = 1/dt;

% Remove temporal mean from each column
A = A - mean(A,1);

% Apply Hamming window
w = hamming(Nt);
Aw = A .* w;

% Fourier transform along time dimension
F = fft(Aw,[],1);

% Two-sided PSD, normalized for window energy
Pxx = abs(F).^2 ./ (Fs*sum(w.^2));

% Retain non-negative frequencies
Nf = floor(Nt/2)+1;
Pxx = Pxx(1:Nf,:);

% Convert to one-sided PSD
% Do not double DC or Nyquist components
if mod(Nt,2)==0
    Pxx(2:end-1,:) = 2*Pxx(2:end-1,:);
else
    Pxx(2:end,:) = 2*Pxx(2:end,:);
end

% average neighboring frequencies
if exist('nf','var')
    w = hanning(nf);w = w/sum(w);
    pad = conv2([ones(nf,1)*Pxx(1,:); Pxx; ones(nf,1)*Pxx(end,:)],w,'same');
    Pxx = pad(nf+1:end-nf,:);
end

% Frequency vector
f = (0:Nf-1)' * Fs/Nt;

end
