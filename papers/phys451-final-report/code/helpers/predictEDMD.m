function prediction = predictEDMD(model, x0, horizon)
%PREDICTEDMD Forecast with the linear model: prediction(h+1,j) = Psi(x0(j))*K^h*decoder.
% The dictionary is evaluated once, at the start; the predicted state is never lifted again.
P = buildDictionary(x0,model.type,model.degree);
prediction = zeros(horizon+1,size(P,1));
for h = 0:horizon
    prediction(h+1,:) = (P*model.decoder).';
    P = P*model.K;
end
end
