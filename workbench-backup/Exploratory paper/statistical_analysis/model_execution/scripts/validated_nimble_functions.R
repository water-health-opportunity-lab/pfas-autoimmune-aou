library(nimble)

nimble_bmi_spline <- nimbleFunction(run = function(x = double(0), breakpoints = double(1), polynomial_coefficients = double(3), 
    lower_value = double(1), lower_slope = double(1), upper_value = double(1), upper_slope = double(1)) {
    returnType(double(1))
    n_intervals <- length(breakpoints) - 1
    n_basis <- length(lower_value)
    result <- numeric(length = n_basis, init = TRUE)
    lower_boundary <- breakpoints[1]
    upper_boundary <- breakpoints[n_intervals + 1]
    if (x < lower_boundary) {
        for (k in 1:n_basis) {
            result[k] <- lower_value[k] + lower_slope[k] * (x - lower_boundary)
        }
    }
    else if (x > upper_boundary) {
        for (k in 1:n_basis) {
            result[k] <- upper_value[k] + upper_slope[k] * (x - upper_boundary)
        }
    }
    else {
        interval <- 1
        for (j in 1:n_intervals) {
            if (x >= breakpoints[j]) {
                interval <- j
            }
        }
        t <- (x - breakpoints[interval])/(breakpoints[interval + 1] - breakpoints[interval])
        for (k in 1:n_basis) {
            result[k] <- polynomial_coefficients[interval, k, 1] + t * (polynomial_coefficients[interval, 
                k, 2] + t * (polynomial_coefficients[interval, k, 3] + t * polynomial_coefficients[interval, 
                k, 4]))
        }
    }
    return(result)
})
nimble_reference_softmax <- nimbleFunction(run = function(nonreference_logits = double(1)) {
    returnType(double(1))
    K <- length(nonreference_logits) + 1
    logits <- numeric(length = K, init = TRUE)
    logits[1] <- 0
    for (k in 2:K) {
        logits[k] <- nonreference_logits[k - 1]
    }
    maximum_logit <- max(logits)
    weights <- exp(logits - maximum_logit)
    probabilities <- weights/sum(weights)
    return(probabilities)
})
nimble_category_indicators <- nimbleFunction(run = function(category = double(0), n_categories = integer(0)) {
    returnType(double(1))
    indicators <- numeric(length = n_categories - 1, init = TRUE)
    for (k in 2:n_categories) {
        indicators[k - 1] <- equals(category, k)
    }
    return(indicators)
})
