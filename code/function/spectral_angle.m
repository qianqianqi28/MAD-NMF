function ang = spectral_angle(x, y)
  denominator = norm(x) * norm(y);

    if denominator == 0
        error('Spectral angle is undefined for zero vectors.');
    end

    cosine = (x' * y) / denominator;

    % Avoid numerical errors outside [-1, 1]
    cosine = max(-1, min(1, cosine));

    ang = acos(cosine);
end