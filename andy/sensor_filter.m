function F = sensor_filter(tau_f)
%SENSOR_FILTER  First-order low-pass on the compass/GPS heading: F(s) = 1/(tau_f*s + 1).
%   tau_f <= 0 returns F = 1 (no filter), so "unfiltered" is just tau_f = 0.
if tau_f <= 0
    F = tf(1, 1);
else
    F = tf(1, [tau_f 1]);
end
end