function w = pccn_zoom_window(Q,radius,fallback)
% Resolve the computed root and theorem interval around q=1.
halfWidth=max([2.5*abs(Q-1),1.3*radius,5e-5]);
w=[1-halfWidth,1+halfWidth];
% Use the supplied window only if a finite centered zoom cannot be formed.
if any(~isfinite(w)) || w(1)>=w(2), w=fallback; end
end
