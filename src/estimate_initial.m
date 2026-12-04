function p0 = estimate_initial(t, X)
% Stage A of the estimation, explicit formulas for the parameter vector
% p0 = [f, alpha_max, beta_max, l_f, l_t, tau]. t must be uniformly sampled.

t = t(:);
[alpha, beta, lfs, lts] = inverse_kinematics(X);
lf = median(lfs);
lt = median(lts);

% f from the zero-padded FFT peak of alpha
a = alpha - mean(alpha);
N = numel(a);
fs = 1/(t(2) - t(1));
nfft = 64*2^nextpow2(N);
A = abs(fft(a, nfft));
freqs = (0:nfft-1)'*fs/nfft;
half = 2:floor(nfft/2);
[~, k] = max(A(half));
f = freqs(half(k));

% tau from the phase: alpha ~ amax*cos(w*t + phi), phi = pi - w*tau
w = 2*pi*f;
phi = angle(sum(a.*exp(-1i*w*t)));
tau = mod((pi - phi)/w, 1/f);

amax = sqrt(2)*std(alpha);

% beta is linear in beta_max: least squares with B = beta for beta_max = 1
[~, B] = gait_angles([f, 0, 1, 0, 0, tau], t);
bmax = (B'*beta)/(B'*B);

p0 = [f, amax, bmax, lf, lt, tau];
end
