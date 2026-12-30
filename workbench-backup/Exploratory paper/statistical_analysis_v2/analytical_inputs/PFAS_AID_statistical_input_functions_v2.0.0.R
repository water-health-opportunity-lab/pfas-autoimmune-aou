standardize_pfas_exposures <-
function (concentration_matrix, center = pfas_center, scale = pfas_scale) 
{
    concentration_matrix <- as.matrix(concentration_matrix)
    stopifnot(identical(colnames(concentration_matrix), names(center)), 
        identical(names(center), names(scale)), all(is.finite(concentration_matrix) & 
            concentration_matrix > 0), all(is.finite(center)), 
        all(is.finite(scale) & scale > 0))
    sweep(sweep(log10(concentration_matrix), 2, center, "-"), 
        2, scale, "/")
}
construct_mixture_design_matrix <-
function (standardized_exposure_matrix, term_specification = mixture_term_specification) 
{
    standardized_exposure_matrix <- as.matrix(standardized_exposure_matrix)
    stopifnot(identical(colnames(standardized_exposure_matrix), 
        pfas_vars), all(is.finite(standardized_exposure_matrix)), 
        !anyDuplicated(term_specification$term), all(term_specification$pfas_1 %in% 
            pfas_vars), all(term_specification$pfas_2[!is.na(term_specification$pfas_2)] %in% 
            pfas_vars))
    design_matrix <- matrix(NA_real_, nrow = nrow(standardized_exposure_matrix), 
        ncol = nrow(term_specification), dimnames = list(rownames(standardized_exposure_matrix), 
            term_specification$term))
    for (m in seq_len(nrow(term_specification))) {
        current_term <- term_specification[m, ]
        first_exposure <- standardized_exposure_matrix[, current_term$pfas_1]
        design_matrix[, m] <- switch(current_term$term_type, 
            `Main effect` = first_exposure, Quadratic = first_exposure^2, 
            `Pairwise interaction` = first_exposure * standardized_exposure_matrix[, 
                current_term$pfas_2], stop("Unrecognized mixture term type."))
    }
    stopifnot(all(is.finite(design_matrix)))
    design_matrix
}
construct_disease_model_inputs <-
function (disease, analysis = c("primary", "complete_case", "additional_adjustment", 
    "additional_adjustment_complete_case")) 
{
    analysis <- match.arg(analysis)
    stopifnot(length(disease) == 1L, disease %in% diseases)
    specification <- analytical_specification_lookup[match(analysis, 
        analytical_specification_lookup$analysis), ]
    participant_indices <- disease_model_population_indices[[disease]][[analysis]]
    stopifnot(length(participant_indices) > 0L, !anyNA(participant_indices), 
        !anyDuplicated(participant_indices), all(participant_indices >= 
            1L & participant_indices <= n_analytical_participants))
    Y <- as.integer(outcome_matrix[participant_indices, disease])
    stopifnot(!anyNA(Y), all(Y %in% c(0L, 1L)), setequal(Y, c(0L, 
        1L)))
    if (specification$adjustment_design == "primary") {
        source_adjustment_matrix <- C_primary
        source_term_specification <- covariate_term_specification
        complete_case_eligibility <- primary_complete_case_eligible
    }
    else {
        source_adjustment_matrix <- C_additional_adjustment
        source_term_specification <- additional_adjustment_term_specification
        complete_case_eligibility <- additional_adjustment_complete_case_eligible
    }
    if (specification$complete_case) {
        stopifnot(all(complete_case_eligibility[participant_indices]))
    }
    C <- source_adjustment_matrix[participant_indices, , drop = FALSE]
    zero_adjustment_terms <- vapply(seq_len(ncol(C)), function(k) {
        all(C[, k] == 0)
    }, logical(1))
    retained_adjustment_indices <- which(!zero_adjustment_terms)
    omitted_adjustment_indices <- which(zero_adjustment_terms)
    retained_term_specification <- source_term_specification[retained_adjustment_indices, 
        ]
    omitted_term_specification <- source_term_specification[omitted_adjustment_indices, 
        ]
    C <- C[, retained_adjustment_indices, drop = FALSE]
    stopifnot(nrow(C) == length(Y), ncol(C) > 0L, all(is.finite(C)), 
        identical(colnames(C), retained_term_specification$term))
    global_zip3_index <- as.integer(participant_zip3_index[participant_indices])
    represented_zip3_indices <- sort(unique(global_zip3_index))
    local_zip3_index <- match(global_zip3_index, represented_zip3_indices)
    M <- M_zip3_observed[represented_zip3_indices, , drop = FALSE]
    zip3_participant_counts <- base::tabulate(local_zip3_index, 
        nbins = length(represented_zip3_indices))
    stopifnot(length(zip3_participant_counts) == length(represented_zip3_indices), 
        all(zip3_participant_counts > 0L), sum(zip3_participant_counts) == 
            length(Y))
    zip3_lookup <- tibble(local_zip3_index = seq_along(represented_zip3_indices), 
        global_zip3_index = represented_zip3_indices, zip3 = analytical_zip3_ids[represented_zip3_indices], 
        n_participants = zip3_participant_counts)
    stopifnot(!anyNA(local_zip3_index), identical(represented_zip3_indices[local_zip3_index], 
        global_zip3_index), identical(rownames(M), zip3_lookup$zip3), 
        identical(colnames(M), mixture_term_names), all(is.finite(M)), 
        all(zip3_lookup$n_participants > 0L), sum(zip3_lookup$n_participants) == 
            length(Y))
    model_data <- list(N = as.integer(length(Y)), J = as.integer(nrow(M)), 
        K = as.integer(ncol(M)), Q = as.integer(ncol(C)), G = as.integer(n_mixture_prior_groups), 
        Y = Y, C = C, M = M, zip3_index = as.integer(local_zip3_index), 
        prior_group = as.integer(mixture_prior_group_index))
    model_metadata <- list(disease = disease, analysis = analysis, 
        analytical_specification = specification, participant_indices = participant_indices, 
        adjustment_term_indices = retained_adjustment_indices, 
        adjustment_term_names = colnames(C), adjustment_term_specification = retained_term_specification, 
        omitted_adjustment_term_indices = omitted_adjustment_indices, 
        omitted_adjustment_term_names = omitted_term_specification$term, 
        omitted_adjustment_term_specification = omitted_term_specification, 
        mixture_term_names = colnames(M), mixture_term_specification = mixture_term_specification, 
        scientific_mixture_parameterization = scientific_mixture_parameterization, 
        zip3_lookup = zip3_lookup)
    list(data = model_data, metadata = model_metadata)
}
validate_disease_model_inputs <-
function (model_inputs) 
{
    model_data <- model_inputs$data
    metadata <- model_inputs$metadata
    participant_indices <- metadata$participant_indices
    specification <- metadata$analytical_specification
    source_matrix <- if (specification$adjustment_design == "primary") {
        C_primary
    }
    else {
        C_additional_adjustment
    }
    source_term_specification <- if (specification$adjustment_design == 
        "primary") {
        covariate_term_specification
    }
    else {
        additional_adjustment_term_specification
    }
    expected_population <- disease_model_population_indices[[metadata$disease]][[metadata$analysis]]
    expected_outcome <- as.integer(outcome_matrix[participant_indices, 
        metadata$disease])
    expected_global_zip3 <- as.integer(participant_zip3_index[participant_indices])
    represented_zip3 <- metadata$zip3_lookup$global_zip3_index
    omitted_terms_valid <- all(vapply(metadata$omitted_adjustment_term_indices, 
        function(k) {
            all(source_matrix[participant_indices, k] == 0)
        }, logical(1)))
    retained_terms_active <- all(vapply(seq_len(model_data$Q), 
        function(k) {
            any(model_data$C[, k] != 0)
        }, logical(1)))
    complete_case_valid <- if (specification$complete_case) {
        eligibility <- if (specification$adjustment_design == 
            "primary") {
            primary_complete_case_eligible
        }
        else {
            additional_adjustment_complete_case_eligible
        }
        all(eligibility[participant_indices]) && !any(metadata$adjustment_term_specification$missingness_term)
    }
    else {
        TRUE
    }
    tibble(criterion = c("Disease-specific population reproduced", 
        "Participant indices unique", "Outcome vector aligned", 
        "Outcome vector binary and complete", "Both outcome classes represented", 
        "Participant dimension consistent", "Adjustment dimension consistent", 
        "Mixture dimension consistent", "Geographic dimension consistent", 
        "All 44 mixture terms retained", "Two mixture prior groups retained", 
        "Prior group assignments reproduced", "Adjustment term names aligned", 
        "Adjustment source variables aligned", "Adjustment matrix values reproduced", 
        "Omitted adjustment terms structurally zero", "Retained adjustment terms active", 
        "Adjustment term partition complete", "Local geographic indices consecutive", 
        "Global geographic assignments reproduced", "ZIP3 lookup aligned with mixture matrix", 
        "ZIP3 participant counts reproduced", "Mixture design values reproduced", 
        "Complete-case eligibility satisfied", "Adjustment dimension within specification", 
        "Scientific mixture parameterization retained", "All model design values finite"), 
        passed = c(identical(participant_indices, expected_population), 
            !anyDuplicated(participant_indices), identical(model_data$Y, 
                expected_outcome), !anyNA(model_data$Y) && all(model_data$Y %in% 
                c(0L, 1L)), setequal(model_data$Y, c(0L, 1L)), 
            model_data$N == length(model_data$Y) && model_data$N == 
                nrow(model_data$C) && model_data$N == length(model_data$zip3_index), 
            model_data$Q == ncol(model_data$C), model_data$K == 
                ncol(model_data$M), model_data$J == nrow(model_data$M) && 
                model_data$J == nrow(metadata$zip3_lookup), model_data$K == 
                44L, model_data$G == 2L, identical(model_data$prior_group, 
                as.integer(mixture_prior_group_index)), identical(colnames(model_data$C), 
                metadata$adjustment_term_names), identical(metadata$adjustment_term_specification$source_variable, 
                source_term_specification$source_variable[metadata$adjustment_term_indices]), 
            identical(model_data$C, source_matrix[participant_indices, 
                metadata$adjustment_term_indices, drop = FALSE]), 
            omitted_terms_valid, retained_terms_active, identical(sort(c(metadata$adjustment_term_indices, 
                metadata$omitted_adjustment_term_indices)), seq_len(ncol(source_matrix))), 
            identical(sort(unique(model_data$zip3_index)), seq_len(model_data$J)), 
            identical(represented_zip3[model_data$zip3_index], 
                expected_global_zip3), identical(rownames(model_data$M), 
                metadata$zip3_lookup$zip3), identical(metadata$zip3_lookup$n_participants, 
                tabulate(model_data$zip3_index, nbins = model_data$J)), 
            identical(model_data$M, M_zip3_observed[represented_zip3, 
                , drop = FALSE]), complete_case_valid, model_data$Q <= 
                specification$expected_adjustment_terms, identical(metadata$scientific_mixture_parameterization, 
                "M0_original"), all(is.finite(model_data$C)) && 
                all(is.finite(model_data$M))))
}
summarize_disease_model_inputs <-
function (model_inputs) 
{
    model_data <- model_inputs$data
    metadata <- model_inputs$metadata
    tibble(analytical_disease = metadata$disease, analysis = metadata$analysis, 
        participants = model_data$N, cases = sum(model_data$Y == 
            1L), controls = sum(model_data$Y == 0L), prevalence_pct = 100 * 
            mean(model_data$Y), zip3_areas = model_data$J, mixture_terms = model_data$K, 
        adjustment_terms = model_data$Q, prior_groups = model_data$G, 
        omitted_adjustment_terms = length(metadata$omitted_adjustment_term_indices), 
        model_data_size_mib = as.numeric(object.size(model_data))/1024^2)
}
construct_standardization_indices <-
function (participant_indices, support_indicator) 
{
    stopifnot(length(support_indicator) == n_analytical_participants, 
        !anyNA(support_indicator), !anyDuplicated(participant_indices), 
        all(participant_indices >= 1L & participant_indices <= 
            n_analytical_participants))
    model_row_indices <- which(support_indicator[participant_indices])
    global_participant_indices <- participant_indices[model_row_indices]
    list(model_row_indices = model_row_indices, global_participant_indices = global_participant_indices)
}
construct_continuous_mixture_prior_inputs <-
function (candidate_id = "H1") 
{
    stopifnot(length(candidate_id) == 1L, candidate_id %in% mixture_prior_candidate_reference$candidate_id)
    candidate <- continuous_mixture_prior_candidates %>% filter(.data$candidate_id == 
        .env$candidate_id) %>% arrange(prior_group_id)
    stopifnot(nrow(candidate) == n_mixture_prior_groups, identical(candidate$prior_group_id, 
        seq_len(n_mixture_prior_groups)), sum(candidate$n_terms) == 
        n_mixture_terms, all(candidate$group_mean_prior_variance > 
        0), all(candidate$group_variance_prior_shape > 2), all(candidate$group_variance_prior_scale > 
        0))
    list(candidate_id = candidate_id, G = as.integer(n_mixture_prior_groups), 
        prior_group = as.integer(mixture_prior_group_index), 
        group_n_terms = as.integer(candidate$n_terms), group_mean_prior_location = candidate$group_mean_prior_location, 
        group_mean_prior_variance = candidate$group_mean_prior_variance, 
        group_mean_prior_precision = candidate$group_mean_prior_precision, 
        group_variance_prior_shape = candidate$group_variance_prior_shape, 
        group_variance_prior_scale = candidate$group_variance_prior_scale, 
        group_precision_prior_shape = candidate$group_precision_prior_shape, 
        group_precision_prior_rate = candidate$group_precision_prior_rate)
}
construct_continuous_nonmixture_prior_inputs <-
function (intercept_candidate = "I1", adjustment_candidate = "A1", 
    geographic_candidate = "U1") 
{
    stopifnot(length(intercept_candidate) == 1L, length(adjustment_candidate) == 
        1L, length(geographic_candidate) == 1L, intercept_candidate %in% 
        continuous_intercept_prior_candidates$candidate_id, adjustment_candidate %in% 
        continuous_adjustment_prior_candidates$candidate_id, 
        geographic_candidate %in% continuous_geographic_prior_candidates$candidate_id)
    intercept_prior <- continuous_intercept_prior_candidates %>% 
        filter(candidate_id == intercept_candidate)
    adjustment_prior <- continuous_adjustment_prior_candidates %>% 
        filter(candidate_id == adjustment_candidate)
    geographic_prior <- continuous_geographic_prior_candidates %>% 
        filter(candidate_id == geographic_candidate)
    stopifnot(nrow(intercept_prior) == 1L, nrow(adjustment_prior) == 
        1L, nrow(geographic_prior) == 1L)
    list(intercept_candidate = intercept_candidate, adjustment_candidate = adjustment_candidate, 
        geographic_candidate = geographic_candidate, intercept_prior_mean = intercept_prior$prior_mean, 
        intercept_prior_variance = intercept_prior$prior_variance, 
        intercept_prior_precision = intercept_prior$prior_precision, 
        adjustment_prior_mean = adjustment_prior$prior_mean, 
        adjustment_prior_variance = adjustment_prior$prior_variance, 
        adjustment_prior_precision = adjustment_prior$prior_precision, 
        geographic_prior_distribution = geographic_prior$distribution, 
        geographic_prior_target = geographic_prior$prior_target, 
        geographic_half_normal_scale = geographic_prior$half_normal_scale, 
        geographic_ig_shape = geographic_prior$inverse_gamma_shape, 
        geographic_ig_scale = geographic_prior$inverse_gamma_scale, 
        geographic_conditional_distribution = geographic_prior$conditional_variance_distribution)
}
construct_standardization_handoff <-
function (model_inputs, support = c("primary", "restrictive", 
    "unrestricted")) 
{
    support <- match.arg(support)
    participant_indices <- model_inputs$metadata$participant_indices
    eligible <- switch(support, primary = participant_primary_support[participant_indices], 
        restrictive = participant_restrictive_support[participant_indices], 
        unrestricted = rep(TRUE, length(participant_indices)))
    stopifnot(!anyNA(eligible))
    model_row_indices <- which(eligible)
    list(model_row_indices = model_row_indices, participant_indices = participant_indices[model_row_indices], 
        zip3_indices = model_inputs$data$zip3_index[model_row_indices])
}
construct_geographic_handoff <-
function (model_inputs, parameterization = c("G3", "G2")) 
{
    parameterization <- match.arg(parameterization)
    global_zip3_indices <- model_inputs$metadata$zip3_lookup$global_zip3_index
    C <- model_inputs$data$C
    D <- switch(parameterization, G2 = D_zip3_G2[global_zip3_indices, 
        , drop = FALSE], G3 = D_zip3_G3[global_zip3_indices, 
        , drop = FALSE])
    deprivation_index <- match(deprivation_term_name, colnames(C))
    if (parameterization == "G3") {
        stopifnot(!is.na(deprivation_index), ncol(D) == 46L)
        C <- C[, -deprivation_index, drop = FALSE]
    }
    list(parameterization = parameterization, C = C, D = D, M_observed = M_zip3_observed[global_zip3_indices, 
        , drop = FALSE], M_alternative = M_zip3_alternative[global_zip3_indices, 
        , drop = FALSE], M_difference = M_zip3_difference[global_zip3_indices, 
        , drop = FALSE], zip3_index = model_inputs$data$zip3_index, 
        deprivation_adjustment_index = deprivation_index)
}
load_statistical_preparation <-
function (output_directory) 
{
    input_directory <- file.path(output_directory, "analytical_inputs")
    input_record <- readRDS(file.path(input_directory, "PFAS_AID_statistical_inputs_v2.0.0.rds"))
    model_record <- readRDS(file.path(output_directory, "models", 
        "PFAS_AID_scientific_model_specification_v2.0.0.rds"))
    stopifnot(identical(input_record$metadata$version, "2.0.0"), 
        identical(model_record$version, "2.0.0"))
    preparation_env <- new.env(parent = baseenv())
    list2env(input_record$objects, envir = preparation_env)
    preparation_env$C_primary <- preparation_env$C_additional_adjustment[, 
        input_record$primary_matrix_columns, drop = FALSE]
    preparation_env$scientific_model_specification <- model_record$specification
    preparation_env$tibble <- tibble::tibble
    preparation_env$as_tibble <- tibble::as_tibble
    preparation_env$filter <- dplyr::filter
    preparation_env$arrange <- dplyr::arrange
    preparation_env$mutate <- dplyr::mutate
    preparation_env$select <- dplyr::select
    preparation_env$pull <- dplyr::pull
    preparation_env$bind_rows <- dplyr::bind_rows
    preparation_env$`%>%` <- dplyr::`%>%`
    preparation_env$setNames <- stats::setNames
    preparation_env$object.size <- utils::object.size
    preparation_env$combn <- utils::combn
    sys.source(file.path(input_directory, "PFAS_AID_statistical_input_functions_v2.0.0.R"), 
        envir = preparation_env)
    preparation_env
}
