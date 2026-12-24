function [x, S, innovation] = filter_update(x, S, z, prediction, H, sigma)
w = S.' * H.';
a = 1 / (w.' * w + sigma^2);
K = S * w * a;
innovation = z - prediction;
x = x + K * innovation;
S = S - K * w.' / (1 + sqrt(a) * sigma);
end
