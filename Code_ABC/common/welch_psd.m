function P = welch_psd(s,nfft,w)
% One-sided Welch power spectral density, 50 % overlap, window w (column), in units per cycle/sample.
n = numel(s); step = nfft/2; nseg = floor((n-nfft)/step)+1; P = zeros(nfft/2+1,1);
for k = 1:nseg
  seg = s((k-1)*step+(1:nfft)); seg = seg(:).*w; F = fft(seg); P = P + abs(F(1:nfft/2+1)).^2;
end
P = P/(nseg*sum(w.^2)); P(2:end-1) = 2*P(2:end-1);
end
