setup_missing_matrix = function(data_matrix, global_na) {
  exclude_loc = matrix(
    FALSE,
    nrow = nrow(data_matrix),
    ncol = ncol(data_matrix)
  )
  rownames(exclude_loc) = rownames(data_matrix)
  colnames(exclude_loc) = colnames(data_matrix)
  if (length(global_na) > 0) {
    if (any(is.na(global_na))) {
      exclude_loc[is.na(data_matrix)] = TRUE
      global_na = global_na[!is.na(global_na)]
    }
    if (any(is.infinite(global_na))) {
      exclude_loc[is.infinite(data_matrix)] = TRUE
      global_na = global_na[!is.infinite(global_na)]
    }
  }
  if (length(global_na) > 0) {
    for (ival in global_na) {
      exclude_loc[data_matrix == ival] = TRUE
    }
  }

  return(exclude_loc)
}

check_if_colnames_null_orunique = function(
  data_matrix,
  arg = rlang::caller_arg(data_matrix),
  call = rlang::caller_env()
) {
  if (is.null(colnames(data_matrix))) {
    cli::cli_abort(
      message = c(
        'Colnames of {.arg {arg}} must be be specified.',
        'x' = 'Currently {.code colnames({arg})} returns \\
                  {colnames(data_matrix)}'
      ),
      call = call
    )
  }

  has_dash = grep("\\-", colnames(data_matrix), value = TRUE)
  if (length(has_dash) > 0) {
    cli::cli_abort(
      message = c(
        'Colnames of {.arg {arg}} cannot contain a dash ("-").',
        'x' = 'Currently, these column names were found with dashes: {has_dash}'
      ),
      call = call
    )
  }

  n_unique_colnames = length(unique(colnames(data_matrix)))
  n_colnames = length(colnames(data_matrix))

  if (n_unique_colnames != n_colnames) {
    cli::cli_abort(
      message = c(
        'Colnames of {.arg {arg}} must be unique.',
        'x' = 'Currently, {.code length(unique(colnames({arg}))} returns \\
                  {n_unique_colnames}, and {.code length(colnames{arg})} returns \\
                  {n_colnames}.'
      ),
      call = call
    )
  }
}

check_if_sampleclasses_match_columns = function(
  data_matrix,
  sample_classes,
  data_arg = rlang::caller_arg(data_matrix),
  sc_arg = rlang::caller_arg(sample_classes),
  call = rlang::caller_env()
) {
  ncol_data = ncol(data_matrix)
  n_samples = length(sample_classes)

  if (ncol_data != n_samples) {
    cli::cli_abort(
      message = c(
        'Number of sample class labels of {.arg {sc_arg}} must match number of columns of {.arg {data_arg}}.',
        'x' = 'Currently {.code ncol({data_arg}) = {ncol_data}}, and {.code length({sc_arg})} = {n_samples}.'
      ),
      call = call
    )
  }
}

check_if_numeric = function(
  data_matrix,
  arg = rlang::caller_arg(data_matrix),
  call = rlang::caller_env()
) {
  if (
    !(is.double(data_matrix) ||
      is.integer(data_matrix) ||
      is.logical(data_matrix))
  ) {
    cli::cli_abort(
      message = c(
        '{.arg {arg}} must be a numeric type.',
        'x' = 'Currently, {.code class({arg}[1])} returns \\
                  {.obj_type_friendly {data_matrix[1]}}'
      ),
      call = call
    )
  }
}

check_matrix_or_df_dimnames = function(
  in_matrix,
  names_to_check = c("index", "ind"),
  in_arg = in_arg,
  call = rlang::caller_env()
) {
  for (iname in names_to_check) {
    if (iname %in% colnames(in_matrix)) {
      cli::cli_abort(
        message = c(
          'x' = "{.arg {in_arg}} can't have the column name '{iname}'."
        ),
        call = call
      )
    }
    if (iname %in% rownames(in_matrix)) {
      cli::cli_abort(
        message = c(
          'x' = "{.arg {in_arg}} can't contain the row name '{iname}'."
        ),
        call = call
      )
    }
  }
}

check_is_missing_names = function(
  in_df,
  has_to_have = c("s1", "s2", "cor"),
  df_arg = df_arg,
  call = rlang::caller_env()
) {
  colnames_df = colnames(in_df)
  missing_have = has_to_have[!(has_to_have %in% colnames_df)]

  if (length(missing_have) > 0) {
    cli::cli_abort(
      message = c('x' = "{.arg {df_arg}} is missing columns '{missing_have}'.")
    )
  }
}

transform_to_matrix = function(
  data_matrix,
  arg = rlang::caller_arg(data_matrix),
  call = rlang::caller_env()
) {
  if (is.data.frame(data_matrix)) {
    cli::cli_inform(
      message = c(
        'i' = '{.arg {arg}} is a data.frame, converting to matrix ...'
      ),
      call = call
    )
    return(as.matrix(data_matrix))
  }
  return(data_matrix)
}

check_furrr = function() {
  if (requireNamespace("furrr", quietly = TRUE)) {
    ncore = future::nbrOfWorkers()
    names(ncore) = NULL
    split_fun = furrr::future_map
  } else {
    ncore = 1
    split_fun = purrr::map
  }
  return(list(ncore = ncore, split_fun = split_fun))
}

check_na_method = function(
  na_method,
  na_arg = rlang::caller_arg(na_method),
  na_call = rlang::caller_env()
) {
  if (na_method %in% 'na.or.complete') {
    cli::cli_abort(
      message = c(
        '\'na.or.complete\' is not a supported value for {.arg use}.',
        'i' = 'Please use one of {.emph all.obs complete.obs pairwise.complete everthing}.'
      ),
      call = na_call
    )
  }
}

check_x_y = function(
  x,
  y,
  x_arg = rlang::caller_arg(x),
  y_arg = rlang::caller_arg(y),
  x_call = rlang::caller_env()
) {
  dim_x = dim(x)

  if (is.null(dim_x) && is.null(y)) {
    cli::cli_abort(
      message = c(
        '{.arg {x_arg}} and {.arg y} should both be provided as vectors, or {.arg {x_arg}} should be matrix-like.',
        'i' = '{.arg {x_arg}} is a single vector, and {.arg y} is `NULL`.'
      ),
      call = x_call
    )
  }

  if (!is.null(dim_x)) {
    check_if_colnames_null_orunique(x, x_arg, x_call)
  }
  x = transform_to_matrix(x, x_arg, x_call)
  check_if_numeric(x, x_arg, x_call)

  if (!is.null(y)) {
    dim_y = dim(y)

    if (!is.null(dim_x) || !is.null(dim_y)) {
      cli::cli_abort(
        message = c(
          'Both {.arg {x_arg}} and {.arg {y_arg}} must be vectors.',
          'i' = '{.code ncol({x_arg})} returns {ncol(x)}, {.code ncol({y_arg})} returns {ncol(y)}.'
        )
      )
    }

    y = transform_to_matrix(y, y_arg, x_call)
    check_if_numeric(y, y_arg, x_call)

    get_length_or_rows = function(in_matrix) {
      in_dim = dim(in_matrix)
      if (is.null(in_dim)) {
        return(length(in_matrix))
      } else {
        return(nrow(in_matrix))
      }
    }
    len_x = get_length_or_rows(x)
    len_y = get_length_or_rows(y)

    if (len_x != len_y) {
      cli::cli_abort(
        message = c(
          "Lengths of {.arg {x_arg}} and {.arg {y_arg}} don't match!",
          'x' = "{.code length({x_arg})} = {len_x} and {.code length({y_arg})} = {len_y}."
        )
      )
    }

    x = cbind(x, y)
    colnames(x) = make.names(c(x_arg, y_arg), unique = TRUE)
  }
  x
}

check_x_y_match_length = function(
  x,
  y,
  x_arg,
  y_arg,
  x_call = rlang::caller_env()
) {
  if (inherits(x, "matrix")) {
    cli::cli_abort(
      message = c(
        'x' = '{.arg {x_arg}} must be a vector, not a matrix!'
      ),
      call = x_call
    )
  }
  if (inherits(y, "matrix")) {
    cli::cli_abort(
      message = c(
        'x' = '{.arg {y_arg}} must be a vector, not a matrix!'
      ),
      call = x_call
    )
  }
  x_class = class(x)
  if (!inherits(x, c("numeric", "double", "integer", "logical"))) {
    cli::cli_abort(
      message = c(
        "{.arg {x_arg}} must be either 'numeric', 'double', 'integer' or 'logical'.",
        'x' = "{.code class({x_arg})} currently returns the type '{x_class}'."
      )
    )
  }
  y_class = class(y)
  if (!inherits(y, c("numeric", "double", "integer", "logical"))) {
    cli::cli_abort(
      message = c(
        "{.arg {y_arg}} must be either 'numeric', 'double', 'integer' or 'logical'.",
        'x' = "{.code class({y_arg})} currently returns the type '{y_class}'."
      )
    )
  }

  len_x = length(x)
  len_y = length(y)

  if (len_x != len_y) {
    cli::cli_abort(
      message = c(
        "Lengths of {.arg {x_arg}} and {.arg {y_arg}} don't match!",
        'x' = "{.code length({x_arg})} = {len_x} and {.code length({y_arg})} = {len_y}."
      )
    )
  }
}


check_valid_parameter = function(
  in_parameter,
  in_arg,
  valid_parameter,
  parameter_name,
  call_env = rlang::caller_env()
) {
  if (!(in_parameter %in% valid_parameter)) {
    cli::cli_abort(
      message = c(
        "{.val {in_parameter}} is not a valid value for the parameter {.arg {parameter_name}}.",
        'x' = "Valid values for '{parameter_name}' are {.val {valid_parameter}}."
      ),
      call = call_env
    )
  }
}
