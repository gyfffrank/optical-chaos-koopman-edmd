function values = evaluateEigenfunctions(model, x)
%EVALUATEEIGENFUNCTIONS Evaluate the right-eigenvector EDMD approximations.
values = buildDictionary(x,model.dictionary,model.degree)*model.eigenvectors;
end
