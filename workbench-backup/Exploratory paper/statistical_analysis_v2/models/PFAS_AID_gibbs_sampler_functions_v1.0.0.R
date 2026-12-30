pg_methods <-
c("BayesLogit_devroye", "pgdraw")
build_gibbs_model <-
function(
    Y,
    C_full,
    M,
    D,
    zip3_index,
    parameterization,
    mixture_group_index,
    deprivation_term_name,
    zip3_labels) {

  parameterization <- match.arg(
    parameterization,
    c("G2", "G3")
  )

  K <- ncol(M)
  J <- nrow(M)

  adjustment_names <- colnames(C_full)
  mixture_names <- colnames(M)

  deprivation_index <- match(
    deprivation_term_name,
    adjustment_names
  )

  beta_indices <- seq_len(K) + 1L

  stopifnot(
    !is.null(adjustment_names),
    !is.null(mixture_names),
    !anyDuplicated(adjustment_names),
    !anyDuplicated(mixture_names),
    !is.na(deprivation_index),
    length(mixture_group_index) == K,
    all(mixture_group_index %in% c(1L, 2L)),
    length(zip3_labels) == J,
    !anyNA(zip3_labels),
    !anyDuplicated(zip3_labels),
    nrow(D) == J,
    all(D[, 1] == 1),
    all(D[, beta_indices, drop = FALSE] == M)
  )

  participant_indices <- seq_along(adjustment_names)

  if (parameterization == "G3") {

    stopifnot(
      ncol(D) == K + 2L,
      all(
        D[zip3_index, ncol(D)] ==
          C_full[, deprivation_index]
      )
    )

    participant_indices <- participant_indices[
      participant_indices != deprivation_index
    ]

  } else {

    stopifnot(ncol(D) == K + 1L)
  }

  C <- C_full[, participant_indices, drop = FALSE]

  design <- prepare_gaussian_design(
    C = C,
    D = D,
    zip3_index = zip3_index,
    Y = Y
  )

  parameter_names <- c(
    "intercept",
    paste0("beta__", mixture_names),
    paste0("adjustment__", adjustment_names),
    paste0("u__", zip3_labels),
    paste0("group_mean__", 1:2),
    paste0("group_variance__", 1:2),
    "geographic_variance"
  )

  stopifnot(!anyDuplicated(parameter_names))

  list(
    design = design,
    parameterization = parameterization,
    mixture_group_index = mixture_group_index,
    beta_indices = beta_indices,
    participant_indices = participant_indices,
    deprivation_index = deprivation_index,
    deprivation_geographic_index = if (
      parameterization == "G3"
    ) {
      ncol(D)
    } else {
      NA_integer_
    },
    adjustment_names = adjustment_names,
    mixture_names = mixture_names,
    zip3_labels = as.character(zip3_labels),
    parameter_names = parameter_names
  )
}
construct_disease_gibbs_model <-
function(
    preparation,
    disease,
    analysis = "primary",
    parameterization = c("G3", "G2")) {

  parameterization <- match.arg(parameterization)

  inputs <- preparation$construct_disease_model_inputs(
    disease = disease,
    analysis = analysis
  )

  geographic <- preparation$construct_geographic_handoff(
    inputs,
    parameterization
  )

  global_zip3_indices <-
    inputs$metadata$zip3_lookup$global_zip3_index

  build_gibbs_model(
    Y = inputs$data$Y,
    C_full = inputs$data$C,
    M = geographic$M_observed,
    D = geographic$D,
    zip3_index = geographic$zip3_index,
    parameterization = parameterization,
    mixture_group_index =
      preparation$mixture_prior_group_index,
    deprivation_term_name =
      preparation$deprivation_term_name,
    zip3_labels =
      preparation$analytical_zip3_ids[global_zip3_indices]
  )
}
construct_gibbs_prior <-
function(
    preparation,
    H = "H1",
    I = "I1",
    A = "A1",
    U = "U1") {

  mixture <- preparation$continuous_mixture_prior_candidates |>
    dplyr::filter(candidate_id == H)

  mixture <- mixture[
    match(
      c("Main effects", "Higher-order effects"),
      mixture$prior_group
    ),
  ]

  intercept <- preparation$continuous_intercept_prior_candidates |>
    dplyr::filter(candidate_id == I)

  adjustment <- preparation$continuous_adjustment_prior_candidates |>
    dplyr::filter(candidate_id == A)

  geographic <- preparation$continuous_geographic_prior_candidates

  U1 <- geographic[geographic$candidate_id == "U1", ]
  U2 <- geographic[geographic$candidate_id == "U2", ]

  stopifnot(
    nrow(mixture) == 2L,
    !anyNA(mixture$prior_group),
    nrow(intercept) == 1L,
    nrow(adjustment) == 1L,
    U %in% c("U1", "U2"),
    nrow(U1) == 1L,
    nrow(U2) == 1L
  )

  list(
    configuration_id = paste(H, I, A, U, sep = "-"),
    mixture_prior = H,
    intercept_prior = I,
    adjustment_prior = A,
    geographic_prior = U,

    intercept_mean = intercept$prior_mean,
    intercept_sd = intercept$prior_sd,

    adjustment_mean = adjustment$prior_mean,
    adjustment_sd = adjustment$prior_sd,

    group_mean_prior_sd = mixture$group_mean_prior_sd,
    group_variance_prior_shape =
      mixture$group_variance_prior_shape,
    group_variance_prior_scale =
      mixture$group_variance_prior_scale,

    geographic_half_normal_scale = U1$half_normal_scale,
    geographic_ig_shape = U2$inverse_gamma_shape,
    geographic_ig_scale = U2$inverse_gamma_scale
  )
}
construct_u1_noncentered_conditional <-
function(
    site_omega,
    site_linear,
    geographic_mean,
    z,
    half_normal_scale
) {

  stopifnot(
    length(site_omega) == length(site_linear),
    length(site_omega) == length(geographic_mean),
    length(site_omega) == length(z),

    all(is.finite(site_omega)),
    all(site_omega > 0),
    all(is.finite(site_linear)),
    all(is.finite(geographic_mean)),
    all(is.finite(z)),

    length(half_normal_scale) == 1L,
    is.finite(half_normal_scale),
    half_normal_scale > 0
  )

  precision <-
    1 / half_normal_scale^2 +
    sum(site_omega * z^2)

  linear_term <- sum(
    z * (
      site_linear -
      site_omega * geographic_mean
    )
  )

  stopifnot(
    is.finite(precision),
    precision > 0,
    is.finite(linear_term)
  )

  list(
    precision = precision,
    linear_term = linear_term,
    mean = linear_term / precision,
    sd = sqrt(1 / precision)
  )
}
draw_gaussian_precision <-
function(Q, h, n = 1L) {

  p <- nrow(Q)

  stopifnot(
    is.matrix(Q),
    ncol(Q) == p,
    length(h) == p,
    all(is.finite(Q)),
    all(is.finite(h)),
    n >= 1,
    n == floor(n)
  )

  Q <- (Q + t(Q)) / 2

  R <- chol(Q)

  conditional_mean <- as.numeric(
    backsolve(R, forwardsolve(t(R), h))
  )

  draws <- backsolve(
    R,
    matrix(rnorm(p * n), nrow = p)
  ) + conditional_mean

  stopifnot(all(is.finite(draws)))

  if (n == 1L) as.numeric(draws) else draws
}
draw_geographic_regression <-
function(
    design,
    a,
    geographic_variance,
    prior_mean,
    prior_precision,
    n = 1L) {

  system <- geographic_regression_system(
    design,
    a,
    geographic_variance,
    prior_mean,
    prior_precision
  )

  draw_gaussian_precision(
    system$Q,
    system$h,
    n = n
  )
}
draw_geographic_variance <-
function(
    J,
    sse,
    prior = c("U1", "U2"),
    n = 1L,
    half_normal_scale = 1,
    ig_shape = 3,
    ig_scale = 2) {

  parameters <- geographic_variance_parameters(
    J = J,
    sse = sse,
    prior = prior,
    half_normal_scale = half_normal_scale,
    ig_shape = ig_shape,
    ig_scale = ig_scale
  )

  stopifnot(
    length(n) == 1L,
    is.finite(n),
    n >= 1,
    n == floor(n)
  )

  variance <- if (parameters$prior == "U1") {

    GIGrvg::rgig(
      n = n,
      lambda = parameters$lambda,
      chi = parameters$chi,
      psi = parameters$psi
    )

  } else {

    1 / rgamma(
      n = n,
      shape = parameters$shape,
      rate = parameters$scale
    )
  }

  stopifnot(
    length(variance) == n,
    all(is.finite(variance)),
    all(variance > 0)
  )

  variance
}
draw_mixture_group_means <-
function(
    beta,
    group_index,
    group_variance,
    group_mean_prior_sd,
    n = 1L) {

  parameters <- mixture_mean_parameters(
    beta,
    group_index,
    group_variance,
    group_mean_prior_sd
  )

  G <- length(parameters$mean)

  draws <- matrix(
    rnorm(
      G * n,
      mean = parameters$mean,
      sd = sqrt(parameters$variance)
    ),
    nrow = G
  )

  if (n == 1L) as.numeric(draws) else draws
}
draw_mixture_group_variances <-
function(
    beta,
    group_index,
    group_mean,
    group_variance_prior_shape,
    group_variance_prior_scale,
    n = 1L) {

  parameters <- mixture_variance_parameters(
    beta,
    group_index,
    group_mean,
    group_variance_prior_shape,
    group_variance_prior_scale
  )

  G <- length(group_mean)

  draws <- matrix(
    1 / rgamma(
      G * n,
      shape = parameters$shape,
      rate = parameters$scale
    ),
    nrow = G
  )

  stopifnot(
    all(is.finite(draws)),
    all(draws > 0)
  )

  if (n == 1L) as.numeric(draws) else draws
}
draw_participant_geographic <-
function(
    system,
    strategy = c("S2", "S1"),
    current_a = NULL,
    n = 1L) {

  strategy <- match.arg(strategy)

  P <- nrow(system$Q_C)
  J <- length(system$q)

  if (strategy == "S2") {

    marginal <- schur_gaussian_system(system)

    gamma <- draw_gaussian_precision(
      marginal$Q,
      marginal$h,
      n = n
    )

  } else {

    stopifnot(
      length(current_a) == J,
      all(is.finite(current_a))
    )

    gamma <- draw_gaussian_precision(
      system$Q_C,
      system$h_C -
        as.numeric(system$B %*% current_a),
      n = n
    )
  }

  gamma <- matrix(gamma, nrow = P, ncol = n)

  a_mean <- (
    system$h_a - crossprod(system$B, gamma)
  ) / system$q

  a <- a_mean +
    matrix(rnorm(J * n), nrow = J) / sqrt(system$q)

  stopifnot(
    all(is.finite(gamma)),
    all(is.finite(a))
  )

  if (n == 1L) {
    gamma <- as.numeric(gamma)
    a <- as.numeric(a)
  }

  list(
    gamma = gamma,
    a = a
  )
}
draw_pg1 <-
function(eta, method = pg_methods) {

  method <- match.arg(method, pg_methods)

  stopifnot(
    is.numeric(eta),
    all(is.finite(eta))
  )

  if (!length(eta)) {
    return(numeric(0))
  }

  omega <- switch(
    method,
    BayesLogit_devroye = BayesLogit::rpg.devroye(
      num = length(eta),
      h = 1L,
      z = eta
    ),
    pgdraw = pgdraw::pgdraw(
      b = 1L,
      c = eta
    )
  )

  stopifnot(
    length(omega) == length(eta),
    all(is.finite(omega)),
    all(omega > 0)
  )

  as.numeric(omega)
}
draw_positive_normal_precision <-
function(
    n = 1L,
    precision,
    linear_term
) {

  stopifnot(
    length(n) == 1L,
    n >= 1L,
    n == floor(n),
    length(precision) == 1L,
    is.finite(precision),
    precision > 0,
    length(linear_term) == 1L,
    is.finite(linear_term)
  )

  scale_precision <- sqrt(precision)

  standardized_mean <-
    linear_term / scale_precision

  stopifnot(is.finite(standardized_mean))

  draws <- numeric(n)

  remaining <- seq_len(n)

  if (standardized_mean >= 0) {

    while (length(remaining) > 0L) {

      proposal <- stats::rnorm(
        length(remaining),
        mean = standardized_mean,
        sd = 1
      )

      accepted <-
        is.finite(proposal) & proposal > 0

      draws[remaining[accepted]] <-
        proposal[accepted] / scale_precision

      remaining <- remaining[!accepted]
    }

  } else {

    lower_bound <- -standardized_mean

    rate_difference <- if (lower_bound > 1e8) {

      1 / lower_bound

    } else {

      2 / (
        sqrt(lower_bound^2 + 4) + lower_bound
      )
    }

    proposal_rate <-
      lower_bound + rate_difference

    while (length(remaining) > 0L) {

      proposal <- stats::rexp(
        length(remaining),
        rate = proposal_rate
      )

      accepted <-
        is.finite(proposal) &
        proposal > 0 &
        log(stats::runif(length(remaining))) <=
        -0.5 * (proposal - rate_difference)^2

      draws[remaining[accepted]] <-
        proposal[accepted] / scale_precision

      remaining <- remaining[!accepted]
    }
  }

  stopifnot(
    all(is.finite(draws)),
    all(draws > 0)
  )

  draws
}
geographic_regression_prior <-
function(model, prior, state) {

  group_index <- model$mixture_group_index

  mean <- c(
    prior$intercept_mean,
    state$group_mean[group_index]
  )

  precision <- c(
    1 / prior$intercept_sd^2,
    1 / state$group_variance[group_index]
  )

  if (model$parameterization == "G3") {

    mean <- c(mean, prior$adjustment_mean)

    precision <- c(
      precision,
      1 / prior$adjustment_sd^2
    )
  }

  list(
    mean = mean,
    precision = precision
  )
}
geographic_regression_system <-
function(
    design,
    a,
    geographic_variance,
    prior_mean,
    prior_precision) {

  L <- design$L

  stopifnot(
    length(a) == design$J,
    length(prior_mean) == L,
    length(prior_precision) == L,
    all(prior_precision > 0),
    geographic_variance > 0
  )

  list(
    Q = design$DtD / geographic_variance +
      diag(prior_precision, nrow = L, ncol = L),

    h = as.numeric(crossprod(design$D, a)) /
      geographic_variance +
      prior_precision * prior_mean
  )
}
geographic_variance_parameters <-
function(
    J,
    sse,
    prior = c("U1", "U2"),
    half_normal_scale = 1,
    ig_shape = 3,
    ig_scale = 2) {

  prior <- match.arg(prior)

  stopifnot(
    length(J) == 1L,
    is.finite(J),
    J >= 1,
    J == floor(J),
    length(sse) == 1L,
    is.finite(sse),
    sse >= 0,
    half_normal_scale > 0,
    ig_shape > 0,
    ig_scale > 0
  )

  if (prior == "U1") {

    if (sse == 0) {
      stop("U1 conditional requires a positive residual sum of squares.")
    }

    return(list(
      prior = prior,
      lambda = (1 - J) / 2,
      chi = sse,
      psi = 1 / half_normal_scale^2,
      shape = NA_real_,
      scale = NA_real_
    ))
  }

  shape <- ig_shape + J / 2
  scale <- ig_scale + sse / 2

  list(
    prior = prior,
    lambda = -shape,
    chi = 2 * scale,
    psi = 0,
    shape = shape,
    scale = scale
  )
}
gibbs_step <-
function(
    model,
    prior,
    state,
    strategy = c("S2", "S1", "S2_I"),
    pg_method) {

  strategy <- match.arg(strategy)
  
  geographic_interweaving <- identical(strategy, "S2_I")

if (geographic_interweaving) {
  stopifnot(
    identical(model$parameterization, "G3"),
    identical(prior$geographic_prior, "U1")
  )
}

  validate_gibbs_state(model, state)

  design <- model$design

  #1. Polya-Gamma auxiliary variables

  eta <- as.numeric(
    design$C %*% state$gamma
  ) + state$a[design$zip3_index]

  omega <- draw_pg1(
    eta,
    method = pg_method
  )

  statistics <- pg_gaussian_statistics(
    design,
    omega
  )

  #2. participant adjustment and geographic intercepts

  system <- participant_geographic_system(
    statistics = statistics,
    geographic_prior_mean = as.numeric(
      design$D %*% state$theta
    ),
    geographic_variance = state$geographic_variance,
    adjustment_prior_mean = rep(
      prior$adjustment_mean,
      design$P
    ),
    adjustment_prior_precision = rep(
      1 / prior$adjustment_sd^2,
      design$P
    )
  )

  updated_gaussian <- draw_participant_geographic(
  system,
  strategy = if (geographic_interweaving) "S2" else strategy,
  current_a = state$a
)

  state$gamma <- updated_gaussian$gamma
  state$a <- updated_gaussian$a

  #3. geographic regression coefficients

  theta_prior <- geographic_regression_prior(
    model,
    prior,
    state
  )

  state$theta <- draw_geographic_regression(
    design = design,
    a = state$a,
    geographic_variance = state$geographic_variance,
    prior_mean = theta_prior$mean,
    prior_precision = theta_prior$precision
  )

  beta <- state$theta[model$beta_indices]

  #4. hierarchical mixture group means

  state$group_mean <- draw_mixture_group_means(
    beta = beta,
    group_index = model$mixture_group_index,
    group_variance = state$group_variance,
    group_mean_prior_sd = prior$group_mean_prior_sd
  )

  #5. hierarchical mixture group variances

  state$group_variance <- draw_mixture_group_variances(
    beta = beta,
    group_index = model$mixture_group_index,
    group_mean = state$group_mean,
    group_variance_prior_shape =
      prior$group_variance_prior_shape,
    group_variance_prior_scale =
      prior$group_variance_prior_scale
  )

  #6. residual geographic variance

  residual_u <- state$a - as.numeric(
    design$D %*% state$theta
  )

  state$geographic_variance <- draw_geographic_variance(
    J = design$J,
    sse = sum(residual_u^2),
    prior = prior$geographic_prior,
    half_normal_scale =
      prior$geographic_half_normal_scale,
    ig_shape = prior$geographic_ig_shape,
    ig_scale = prior$geographic_ig_scale
  )

  #7.optional non-centered geographic interweaving
  
  if (geographic_interweaving) {
    state <- interweave_u1_from_statistics(
    model = model,
    prior = prior,
    state = state,
    statistics = statistics
  )
}
  
  validate_gibbs_state(model, state)

  state
}
initialize_gibbs_state <-
function(model, prior) {

  design <- model$design

  group_variance <- prior$group_variance_prior_scale /
    (prior$group_variance_prior_shape - 1)

  group_mean <- rnorm(
    2L,
    sd = prior$group_mean_prior_sd / 2
  )

  variance <- if (prior$geographic_prior == "U1") {
    prior$geographic_half_normal_scale^2
  } else {
    prior$geographic_ig_scale /
      (prior$geographic_ig_shape - 1)
  }

  initial_state <- list(
    group_mean = group_mean,
    group_variance = group_variance,
    geographic_variance = variance
  )

  theta_prior <- geographic_regression_prior(
    model,
    prior,
    initial_state
  )

  initial_state$theta <- rnorm(
    design$L,
    mean = theta_prior$mean,
    sd = 0.25 / sqrt(theta_prior$precision)
  )

  initial_state$gamma <- rnorm(
    design$P,
    mean = prior$adjustment_mean,
    sd = 0.25 * prior$adjustment_sd
  )

  initial_state$a <- as.numeric(
    design$D %*% initial_state$theta
  ) + rnorm(
    design$J,
    sd = sqrt(variance)
  )

  initial_state
}
interweave_u1_from_statistics <-
function(
    model,
    prior,
    state,
    statistics
) {

  site_linear <- statistics$kappa_zip3 -
    as.numeric(
      crossprod(
        statistics$B,
        state$gamma
      )
    )

  interweave_u1_geographic_state(
    model = model,
    prior = prior,
    state = state,
    site_omega = statistics$w_zip3,
    site_linear = site_linear
  )
}
interweave_u1_geographic_state <-
function(
    model,
    prior,
    state,
    site_omega,
    site_linear
) {

  stopifnot(
    identical(prior$geographic_prior, "U1"),
    is.finite(state$geographic_variance),
    state$geographic_variance > 0
  )

  geographic_mean <- as.numeric(
    model$design$D %*% state$theta
  )

  z <- (
    state$a - geographic_mean
  ) / sqrt(state$geographic_variance)

  conditional <-
    construct_u1_noncentered_conditional(
      site_omega = site_omega,
      site_linear = site_linear,
      geographic_mean = geographic_mean,
      z = z,
      half_normal_scale =
        prior$geographic_half_normal_scale
    )

  updated_sigma <- draw_positive_normal_precision(
    n = 1L,
    precision = conditional$precision,
    linear_term = conditional$linear_term
  )

  state$geographic_variance <- updated_sigma^2

  state$a <- geographic_mean + updated_sigma * z

  validate_gibbs_state(model, state)

  state
}
mixture_mean_parameters <-
function(
    beta,
    group_index,
    group_variance,
    group_mean_prior_sd) {

  G <- length(group_variance)

  stopifnot(
    length(beta) == length(group_index),
    length(group_mean_prior_sd) == G,
    all(group_index %in% seq_len(G)),
    all(group_variance > 0),
    all(group_mean_prior_sd > 0)
  )

  counts <- tabulate(group_index, nbins = G)

  stopifnot(all(counts > 0L))

  group_sums <- as.numeric(rowsum(
    matrix(beta, ncol = 1),
    group_index,
    reorder = TRUE
  ))

  precision <- counts / group_variance +
    1 / group_mean_prior_sd^2

  list(
    mean = (group_sums / group_variance) / precision,
    variance = 1 / precision
  )
}
mixture_variance_parameters <-
function(
    beta,
    group_index,
    group_mean,
    group_variance_prior_shape,
    group_variance_prior_scale) {

  G <- length(group_mean)

  stopifnot(
    length(beta) == length(group_index),
    length(group_variance_prior_shape) == G,
    length(group_variance_prior_scale) == G,
    all(group_index %in% seq_len(G)),
    all(group_variance_prior_shape > 0),
    all(group_variance_prior_scale > 0)
  )

  counts <- tabulate(group_index, nbins = G)

  stopifnot(all(counts > 0L))

  group_sse <- as.numeric(rowsum(
    matrix(
      (beta - group_mean[group_index])^2,
      ncol = 1
    ),
    group_index,
    reorder = TRUE
  ))

  list(
    shape = group_variance_prior_shape + counts / 2,
    scale = group_variance_prior_scale + group_sse / 2
  )
}
pack_scientific_draw <-
function(model, state) {

  scientific_state <- reconstruct_scientific_state(
    model,
    state
  )

  draw <- as.numeric(
    unlist(scientific_state, use.names = FALSE)
  )

  stopifnot(length(draw) == length(model$parameter_names))

  setNames(draw, model$parameter_names)
}
participant_geographic_system <-
function(
    statistics,
    geographic_prior_mean,
    geographic_variance,
    adjustment_prior_mean,
    adjustment_prior_precision) {

  P <- nrow(statistics$A)
  J <- length(statistics$w_zip3)

  stopifnot(
    length(geographic_prior_mean) == J,
    length(adjustment_prior_mean) == P,
    length(adjustment_prior_precision) == P,
    all(adjustment_prior_precision > 0),
    is.finite(geographic_variance),
    geographic_variance > 0
  )

  Q_C <- statistics$A + diag(
    adjustment_prior_precision,
    nrow = P,
    ncol = P
  )

  list(
    Q_C = (Q_C + t(Q_C)) / 2,
    B = statistics$B,
    q = statistics$w_zip3 + 1 / geographic_variance,
    h_C = statistics$kappa_C +
      adjustment_prior_precision * adjustment_prior_mean,
    h_a = statistics$kappa_zip3 +
      geographic_prior_mean / geographic_variance
  )
}
pg_gaussian_statistics <-
function(design, omega) {

  stopifnot(
    length(omega) == design$N,
    all(is.finite(omega)),
    all(omega > 0)
  )

  weighted_C <- design$C * omega

  list(
    A = crossprod(design$C, weighted_C),
    B = t(rowsum(
      weighted_C,
      design$zip3_index,
      reorder = TRUE
    )),
    w_zip3 = as.numeric(
      rowsum(
        matrix(omega, ncol = 1),
        design$zip3_index,
        reorder = TRUE
      )
    ),
    kappa_C = design$kappa_C,
    kappa_zip3 = design$kappa_zip3
  )
}
prepare_gaussian_design <-
function(C, D, zip3_index, Y) {

  N <- nrow(C)
  J <- nrow(D)

  stopifnot(
    is.matrix(C),
    is.matrix(D),
    ncol(C) > 0L,
    ncol(D) > 0L,
    length(Y) == N,
    length(zip3_index) == N,
    all(Y %in% c(0, 1)),
    all(zip3_index %in% seq_len(J)),
    all(tabulate(zip3_index, nbins = J) > 0),
    all(is.finite(C)),
    all(is.finite(D))
  )

  zip3_index <- as.integer(zip3_index)
  kappa <- Y - 0.5

  list(
    N = N,
    J = J,
    P = ncol(C),
    L = ncol(D),
    C = C,
    D = D,
    Y = Y,
    zip3_index = zip3_index,
    kappa = kappa,
    kappa_C = as.numeric(crossprod(C, kappa)),
    kappa_zip3 = as.numeric(
      rowsum(
        matrix(kappa, ncol = 1),
        zip3_index,
        reorder = TRUE
      )
    ),
    DtD = crossprod(D)
  )
}
reconstruct_scientific_state <-
function(model, state) {

  adjustment <- numeric(
    length(model$adjustment_names)
  )

  adjustment[model$participant_indices] <- state$gamma

  if (model$parameterization == "G3") {

    adjustment[model$deprivation_index] <-
      state$theta[model$deprivation_geographic_index]
  }

  residual_u <- state$a - as.numeric(
    model$design$D %*% state$theta
  )

  list(
    intercept = state$theta[1],
    beta = state$theta[model$beta_indices],
    adjustment = adjustment,
    u = residual_u,
    group_mean = state$group_mean,
    group_variance = state$group_variance,
    geographic_variance = state$geographic_variance
  )
}
run_gibbs_chain <-
function(
    model,
    prior,
    strategy = c("S2", "S1", "S2_I"),
    iterations,
    warmup,
    seed,
    chain_id = 1L,
    thin = 1L,
    initial_state = NULL,
    pg_method) {

  strategy <- match.arg(strategy)

  stopifnot(
    iterations >= 1,
    warmup >= 0,
    warmup < iterations,
    thin >= 1,
    iterations == floor(iterations),
    warmup == floor(warmup),
    thin == floor(thin),
    warmup + thin <= iterations
  )

  set.seed(seed)

  state <- if (is.null(initial_state)) {
    initialize_gibbs_state(model, prior)
  } else {
    initial_state
  }

  validate_gibbs_state(model, state)

  initial_state <- state

  retained_iterations <- seq.int(
    from = warmup + thin,
    to = iterations,
    by = thin
  )

  draws <- matrix(
    NA_real_,
    nrow = length(retained_iterations),
    ncol = length(model$parameter_names),
    dimnames = list(NULL, model$parameter_names)
  )

  retained_index <- 0L

  elapsed <- system.time({

    for (iteration in seq_len(iterations)) {

      state <- gibbs_step(
        model = model,
        prior = prior,
        state = state,
        strategy = strategy,
        pg_method = pg_method
      )

      if (
        iteration > warmup &&
        (iteration - warmup) %% thin == 0L
      ) {

        retained_index <- retained_index + 1L

        draws[retained_index, ] <-
          pack_scientific_draw(model, state)
      }
    }

  })[["elapsed"]]

  stopifnot(
    retained_index == length(retained_iterations),
    all(is.finite(draws))
  )

  list(
    draws = draws,
    draw_index = data.frame(
      chain_id = chain_id,
      iteration = retained_iterations
    ),
    initial_state = initial_state,
    final_state = state,
    final_rng_state = get(
      ".Random.seed",
      envir = .GlobalEnv
    ),
    metadata = list(
      architecture = paste(
        model$parameterization,
        strategy,
        sep = "_"
      ),
      prior_configuration = prior$configuration_id,
      pg_method = pg_method,
      seed = seed,
      iterations = iterations,
      warmup = warmup,
      thin = thin,
      elapsed_seconds = elapsed,
      retained_draws = nrow(draws)
    )
  )
}
schur_gaussian_system <-
function(system) {

  B_scaled <- sweep(
    system$B,
    2L,
    sqrt(system$q),
    "/"
  )

  Q <- system$Q_C - tcrossprod(B_scaled)

  h <- system$h_C - as.numeric(
    system$B %*% (system$h_a / system$q)
  )

  list(
    Q = (Q + t(Q)) / 2,
    h = h
  )
}
validate_gibbs_state <-
function(model, state) {

  design <- model$design

  stopifnot(
    length(state$gamma) == design$P,
    length(state$a) == design$J,
    length(state$theta) == design$L,
    length(state$group_mean) == 2L,
    length(state$group_variance) == 2L,
    length(state$geographic_variance) == 1L,
    all(is.finite(unlist(state))),
    all(state$group_variance > 0),
    state$geographic_variance > 0
  )

  invisible(TRUE)
}
