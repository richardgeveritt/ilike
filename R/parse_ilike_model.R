get_text_between_first_pair_of_matching_parentheses <- function(my_string)
{
  # Find the positions of open and closed brackets
  bracket_positions = c(0,0)
  bracket_positions[1] = regexpr("\\(", my_string)[1]
  bracket_positions[2] = regexpr("\\)", my_string)[1]

  # Check if there is at least one pair of brackets
  if (any(bracket_positions > 0))
  {
    text_between_parentheses = substr(my_string, bracket_positions[1], bracket_positions[2])
    return(text_between_parentheses)#return(gsub("\\(|\\)", "", text_between_parentheses))
  }
  else
  {
    return("")
  }
}

# Scan an R expression character by character, tracking the depth of (), []
# and {} and whether we are inside a string ('...', "..." or `...`, with
# backslash escapes). Returns, for each character, TRUE if it is at the top
# level (depth 0, outside any string).
top_level_characters <- function(chars)
{
  top_level = logical(length(chars))
  depth = 0
  quote = ""
  escaped = FALSE
  for (k in seq_along(chars))
  {
    char = chars[k]
    if (quote != "")
    {
      if (escaped)
        escaped = FALSE
      else if (char == "\\")
        escaped = TRUE
      else if (char == quote)
        quote = ""
      next
    }
    if (char %in% c("'", '"', "`"))
    {
      quote = char
      next
    }
    if (char %in% c("(", "[", "{"))
    {
      depth = depth + 1
      next
    }
    if (char %in% c(")", "]", "}"))
    {
      depth = depth - 1
      next
    }
    top_level[k] = (depth == 0)
  }
  return(top_level)
}

# Split at commas that are not inside brackets of any kind or strings, e.g.
# 'dnorm(x,1,log=TRUE),c(1,2),"a,b"' -> 'dnorm(x,1,log=TRUE)', 'c(1,2)', '"a,b"'.
split_string_at_comma_ignoring_parentheses <- function(input_string)
{
  chars = strsplit(input_string, "")[[1]]
  if (length(chars) == 0)
    return("")
  split_points = which(top_level_characters(chars) & (chars == ","))
  starts = c(1, split_points + 1)
  ends = c(split_points - 1, length(chars))
  result = mapply(function(a, b) { if (b < a) "" else paste(chars[a:b], collapse = "") }, starts, ends)
  return(trimws(unname(result)))
}

# Position of the "=" in an assignment "name=expression" written in a block
# header: the first "=" at the top level that is not part of "==", "<=", ">="
# or "!=". Named arguments (log=TRUE) are inside brackets, so they are not
# found. Returns 0 if there is no assignment.
find_top_level_assignment <- function(input_string)
{
  chars = strsplit(input_string, "")[[1]]
  if (length(chars) == 0)
    return(0)
  top_level = top_level_characters(chars)
  for (k in seq_along(chars))
  {
    if (top_level[k] && chars[k] == "=")
    {
      previous_char = if (k > 1) chars[k-1] else ""
      next_char = if (k < length(chars)) chars[k+1] else ""
      if (!(previous_char %in% c("=", "<", ">", "!")) && (next_char != "="))
        return(k)
    }
  }
  return(0)
}

# A file named inside an ilike file (e.g. the inner model of an
# algorithmic_likelihood): an absolute path is used as it is; a relative path
# is looked for relative to the directories of the files given to compile, in
# order, and then relative to the working directory.
resolve_included_file <- function(filename, source_directories, block_name = "", line_counter = 0)
{
  is_absolute = grepl("^(/|~|[A-Za-z]:[/\\\\])", filename)
  if (is_absolute)
  {
    if (!file.exists(path.expand(filename)))
      stop(paste("Block ",block_name,", line number ",line_counter,": file ",filename," not found.",sep=""))
    return(path.expand(filename))
  }
  candidates = c(file.path(source_directories, filename), filename)
  for (candidate in candidates)
  {
    if (file.exists(candidate))
      return(normalizePath(candidate))
  }
  stop(paste("Block ",block_name,", line number ",line_counter,": file ",filename," not found (looked in: ",paste(unique(c(source_directories, getwd())), collapse=", "),").",sep=""))
}

convert_dollar <- function(input_string)
{
  gsub("\\$", ".", input_string)
}

my_julia_source = function(filename,
                           julia_required_libraries=c())
{
  # Read the content of the Julia file
  file_content <- readLines(filename)

  # Define a regular expression pattern to identify function definitions
  function_pattern <- "^function\\s+(\\w+)"

  # Initialize variables
  current_function <- NULL
  current_lines <- NULL

  output = list()
  list_names = c()

  # Loop through each line in the file
  for (line in file_content) {
    # Check if the line matches the function pattern
    if (grepl(function_pattern, line)) {
      # If a function is already being processed, write it to a file
      if (!is.null(current_function)) {

        function_name <- strsplit(current_function, "\\(")[[1]][1]
        #assign(function_name,JuliaConnectoR::juliaEval(paste(current_lines,collapse="\n")))
        assign(function_name,JuliaCall::julia_eval(paste(current_lines,collapse="\n")))
        output = append(output,eval(parse(text=function_name)))
        list_names = c(list_names,function_name)
        #writeLines(current_lines, paste0(current_function, ".jl"))
      }
      else {
        #JuliaConnectoR::juliaEval(paste(current_lines,collapse="\n"))
        #JuliaCall::julia_eval(paste(current_lines,collapse="\n"))
        if (length(julia_required_libraries)>0)
        {
          for (i in 1:length(julia_required_libraries))
          {
            JuliaCall::julia_install_package(julia_required_libraries[i])
            JuliaCall::julia_library(julia_required_libraries[i])
          }
        }
      }

      # Extract the function name from the line
      current_function <- sub(function_pattern, "\\1", line)
      # Reset the lines buffer
      current_lines <- NULL
    }

    # Add the current line to the lines buffer
    current_lines <- c(current_lines, line)
  }

  # Write the last function to a file
  if (!is.null(current_function)) {

    function_name <- strsplit(current_function, "\\(")[[1]][1]
    #assign(function_name,JuliaConnectoR::juliaEval(paste(current_lines,collapse="\n")))
    assign(function_name,JuliaCall::julia_eval(paste(current_lines,collapse="\n")))
    output = append(output,eval(parse(text=function_name)))
    list_names = c(list_names,function_name)

    #writeLines(current_lines, paste0(current_function, ".jl"))
  }

  names(output) = list_names
  return(output)
}

ilike_parse <- function(input,
                        constants = list())
{
  # The variables used in the expression (function names and named-argument
  # names, e.g. "log" in log=TRUE, are not variables).
  parsed = tryCatch(parse(text=input, keep.source=FALSE),
                    error = function(e) stop(paste("Could not parse the R expression ", input, ": ", conditionMessage(e), sep="")))
  required_args <- unique(all.vars(parsed))

  parameter_arguments = c()

  if (length(required_args)>0)
  {
    for (i in 1:length(required_args))
    {
      h = required_args[i]

      if ( (nchar(h)>1) && (substr(h,1,1)=="p") && (!grepl("\\D",substr(h,2,nchar(h)))) )
      {
        parameter_number = as.numeric(substr(h,2,nchar(h)))
        if (parameter_number<=length(constants))
        {
          parameter_arguments = c(parameter_arguments,h)
          do.call("<-",list(h, constants[[parameter_number]]))
        }
        else
        {
          stop(paste("In call ",input,", parameter ",as.numeric(substr(h,2,nchar(h)))," not found in constants (constants has length ",length(constants),").",sep=""))
        }
      }
    }

    # If p1, etc are in the list, remove from arg list, set p1=, etc. Then should be used by function.
    required_args = setdiff(required_args,parameter_arguments)
  }

  #eval(parse(text = paste('result_function <- function(', paste(required_args,collapse=","), ') { return(' , input , ')}', sep='')))
  result_function_text = paste(' <- function(', paste(required_args,collapse=","), ') { return(' , input , ')}', sep='')
  return(list(result_function_text,required_args))
}

factor_processing = function(factor_number,blocks,block_name,prior_function_types,custom_likelihood_function_types,sbi_likelihood_function_types,linear_gaussian_data_model_types,nonlinear_gaussian_data_model_types,other_likelihood_function_types,line_counter,print_block_ends)
{
  # Is this a continuation of the current factor, or a new one?

  all_names = c(prior_function_types,custom_likelihood_function_types,sbi_likelihood_function_types,linear_gaussian_data_model_types,nonlinear_gaussian_data_model_types,other_likelihood_function_types)

  # Get the current factor info.
  if ("factor" %in% names(blocks))
  {
    current_factor_info = blocks[["factor"]][[factor_number]]

    current_factor_names = names(current_factor_info)

    if (block_name %in% prior_function_types)
    {
      if ("prior" %in% names(current_factor_info))
      {
        # factor is complete
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("evaluate_log_prior" %in% names(current_factor_info)) || ("simulate_prior" %in% names(current_factor_info)) || ("evaluate_gradient_log_prior" %in% names(current_factor_info)) || ("evaluate_second_gradient_log_prior" %in% names(current_factor_info)) )
      {
        # factor is complete
        if ( ("evaluate_log_prior" %in% names(current_factor_info)) && (block_name=="evaluate_log_prior") )
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
        }
        else if ( ("simulate_prior" %in% names(current_factor_info)) && (block_name=="simulate_prior") )
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
        }
        else if ( ("evaluate_gradient_log_prior" %in% names(current_factor_info)) && (block_name=="evaluate_gradient_log_prior") )
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
        }
        else if ( ("evaluate_second_gradient_log_prior" %in% names(current_factor_info)) && (block_name=="evaluate_second_gradient_log_prior") )
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
        }
      }

      # If any of the existing parts of the factor are of a completely different type to the block_name then make a new factor.
      all_other_names = setdiff(all_names,prior_function_types)
      for (i in 1:length(current_factor_names))
      {
        if ( current_factor_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
          break
        }
      }
    }
    else if (block_name %in% custom_likelihood_function_types)
    {
      # factor is complete
      if ( ("evaluate_log_likelihood" %in% names(current_factor_info)) && (block_name=="evaluate_log_likelihood") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("evaluate_gradient_log_likelihood" %in% names(current_factor_info)) && (block_name=="evaluate_gradient_log_likelihood") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("evaluate_second_gradient_log_likelihood" %in% names(current_factor_info)) && (block_name=="evaluate_second_gradient_log_likelihood") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }

      # If any of the existing parts of the factor are of a completely different type to the block_name then make a new factor.
      all_other_names = setdiff(all_names,custom_likelihood_function_types)
      for (i in 1:length(current_factor_names))
      {
        if ( current_factor_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
          break
        }
      }
    }
    # else if (block_name %in% file_likelihood_function_types)
    # {
    #   # factor is complete
    #   if ( ("importance_sample" %in% names(current_factor_info)) && (block_name=="importance_sample") )
    #   {
    #     print_factor_info(factor_number,blocks,line_counter-1)
    #     factor_number = factor_number + 1
    #   }
    #   else if ( ("smc_mcmc_move" %in% names(current_factor_info)) && (block_name=="smc_mcmc_move") )
    #   {
    #     print_factor_info(factor_number,blocks,line_counter-1)
    #     factor_number = factor_number + 1
    #   }
    #
    #   # If any of the existing parts of the factor are of a completely different type to the block_name then make a new factor.
    #   all_other_names = setdiff(all_names,file_likelihood_function_types)
    #   for (i in 1:length(current_factor_names))
    #   {
    #     if ( current_factor_names[i] %in% all_other_names)
    #     {
    #       print_factor_info(factor_number,blocks,line_counter-1)
    #       factor_number = factor_number + 1
    #       break
    #     }
    #   }
    # }
    else if (block_name %in% sbi_likelihood_function_types)
    {
      # factor is complete
      if ( ("simulate_data_model" %in% names(current_factor_info)) && (block_name=="simulate_data_model") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("sbi_likelihood" %in% names(current_factor_info)) && (block_name=="sbi_likelihood") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("summary_statistics" %in% names(current_factor_info)) && (block_name=="summary_statistics") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("data_variable" %in% names(current_factor_info)) && (block_name=="data_variable") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }

      # If any of the existing parts of the factor are of a completely different type to the block_name then make a new factor.
      all_other_names = setdiff(all_names,sbi_likelihood_function_types)
      for (i in 1:length(current_factor_names))
      {
        if ( current_factor_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
          break
        }
      }
    }
    else if (block_name %in% linear_gaussian_data_model_types)
    {
      # factor is complete
      if ( ("linear_gaussian_data_model" %in% names(current_factor_info)) && (block_name=="linear_gaussian_data_model") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("linear_gaussian_data_matrix" %in% names(current_factor_info)) && (block_name=="linear_gaussian_data_matrix") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("linear_gaussian_data_covariance" %in% names(current_factor_info)) && (block_name=="linear_gaussian_data_covariance") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("linear_gaussian_data_variable" %in% names(current_factor_info)) && (block_name=="linear_gaussian_data_variable") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("linear_gaussian_data_state_variable" %in% names(current_factor_info)) && (block_name=="linear_gaussian_data_state_variable") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }

      # If any of the existing parts of the factor are of a completely different type to the block_name then make a new factor.
      all_other_names = setdiff(all_names,linear_gaussian_data_model_types)
      for (i in 1:length(current_factor_names))
      {
        if ( current_factor_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
          break
        }
      }
    }
    else if (block_name %in% nonlinear_gaussian_data_model_types)
    {
      # factor is complete
      if ( ("nonlinear_gaussian_data_model" %in% names(current_factor_info)) && (block_name=="nonlinear_gaussian_data_model") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("nonlinear_gaussian_data_function" %in% names(current_factor_info)) && (block_name=="nonlinear_gaussian_data_function") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("nonlinear_gaussian_data_covariance" %in% names(current_factor_info)) && (block_name=="nonlinear_gaussian_data_covariance") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }
      else if ( ("nonlinear_gaussian_data_variable" %in% names(current_factor_info)) && (block_name=="nonlinear_gaussian_data_variable") )
      {
        if (print_block_ends)
        {
          print_factor_info(factor_number,blocks,line_counter-1)
        }
        factor_number = factor_number + 1
      }

      # If any of the existing parts of the factor are of a completely different type to the block_name then make a new factor.
      all_other_names = setdiff(all_names,nonlinear_gaussian_data_model_types)
      for (i in 1:length(current_factor_names))
      {
        if ( current_factor_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_factor_info(factor_number,blocks,line_counter-1)
          }
          factor_number = factor_number + 1
          break
        }
      }
    }
    else if (block_name %in% other_likelihood_function_types)
    {
      if (print_block_ends)
      {
        print_factor_info(factor_number,blocks,line_counter-1)
      }
      factor_number = factor_number + 1
    }
    else
    {
      stop(paste("Invalid block: ",block_name,'.',sep=""))
    }
  }
  else
  {
    factor_number = factor_number + 1
  }

  return(factor_number)
}

transition_model_processing = function(transition_model_number,blocks,block_name,ilike_transition_model_types,linear_gaussian_transition_model_types,nonlinear_gaussian_transition_model_types,custom_transition_model_types,line_counter,print_block_ends)
{
  # Is this a continuation of the current transition_model, or a new one?

  all_names = c(ilike_transition_model_types,linear_gaussian_transition_model_types,nonlinear_gaussian_transition_model_types,custom_transition_model_types)

  # Get the current transition_model info.
  if ("transition_model" %in% names(blocks))
  {
    current_transition_model_info = blocks[["transition_model"]][[transition_model_number]]

    current_transition_model_names = names(current_transition_model_info)

    if (block_name %in% ilike_transition_model_types)
    {
      # transition_model is complete
      if ( ("transition_model" %in% names(current_transition_model_info)) && (block_name=="transition_model") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }

      # If any of the existing parts of the transition_model are of a completely different type to the block_name then make a new transition_model.
      all_other_names = setdiff(all_names,ilike_transition_model_types)
      for (i in 1:length(current_transition_model_names))
      {
        if ( current_transition_model_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_transition_model_info(transition_model_number,blocks,line_counter-1)
          }
          transition_model_number = transition_model_number + 1
          break
        }
      }
    }
    else if (block_name %in% custom_transition_model_types)
    {
      # transition_model is complete
      if ( ("evaluate_log_transition_model" %in% names(current_transition_model_info)) && (block_name=="evaluate_log_transition_model") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("simulate_transition_model" %in% names(current_transition_model_info)) && (block_name=="simulate_transition_model") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }

      # If any of the existing parts of the transition_model are of a completely different type to the block_name then make a new transition_model.
      all_other_names = setdiff(all_names,custom_transition_model_types)
      for (i in 1:length(current_transition_model_names))
      {
        if ( current_transition_model_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_transition_model_info(transition_model_number,blocks,line_counter-1)
          }
          transition_model_number = transition_model_number + 1
          break
        }
      }
    }
    else if (block_name %in% linear_gaussian_transition_model_types)
    {
      # transition_model is complete
      if ( ("linear_gaussian_transition_model" %in% names(current_transition_model_info)) && (block_name=="linear_gaussian_transition_model") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("linear_gaussian_transition_matrix" %in% names(current_transition_model_info)) && (block_name=="linear_gaussian_transition_matrix") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("linear_gaussian_transition_covariance" %in% names(current_transition_model_info)) && (block_name=="linear_gaussian_transition_covariance") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("linear_gaussian_transition_variable" %in% names(current_transition_model_info)) && (block_name=="linear_gaussian_transition_variable") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }

      # If any of the existing parts of the transition_model are of a completely different type to the block_name then make a new transition_model.
      all_other_names = setdiff(all_names,linear_gaussian_transition_model_types)
      for (i in 1:length(current_transition_model_names))
      {
        if ( current_transition_model_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_transition_model_info(transition_model_number,blocks,line_counter-1)
          }
          transition_model_number = transition_model_number + 1
          break
        }
      }
    }
    else if (block_name %in% nonlinear_gaussian_transition_model_types)
    {
      # transition_model is complete
      if ( ("nonlinear_gaussian_transition_model" %in% names(current_transition_model_info)) && (block_name=="nonlinear_gaussian_transition_model") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("nonlinear_gaussian_transition_function" %in% names(current_transition_model_info)) && (block_name=="nonlinear_gaussian_transition_function") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("nonlinear_gaussian_transition_variable" %in% names(current_transition_model_info)) && (block_name=="nonlinear_gaussian_transition_variable") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }
      else if ( ("nonlinear_gaussian_transition_covariance" %in% names(current_transition_model_info)) && (block_name=="nonlinear_gaussian_transition_covariance") )
      {
        if (print_block_ends)
        {
          print_transition_model_info(transition_model_number,blocks,line_counter-1)
        }
        transition_model_number = transition_model_number + 1
      }

      # If any of the existing parts of the transition_model are of a completely different type to the block_name then make a new transition_model.
      all_other_names = setdiff(all_names,nonlinear_gaussian_transition_model_types)
      for (i in 1:length(current_transition_model_names))
      {
        if ( current_transition_model_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_transition_model_info(transition_model_number,blocks,line_counter-1)
          }
          transition_model_number = transition_model_number + 1
          break
        }
      }
    }
    else
    {
      stop(paste("Invalid block: ",block_name,'.',sep=""))
    }
  }
  else
  {
    transition_model_number = transition_model_number + 1
  }

  return(transition_model_number)
}

potential_function_processing = function(potential_function_number,blocks,block_name,custom_potential_function_types,ilike_potential_function_types,line_counter,print_block_ends)
{
  # Is this a continuation of the current potential_function, or a new one?

  all_names = c(custom_potential_function_types,ilike_potential_function_types)

  # Get the current potential_function info.
  if ("potential_function" %in% names(blocks))
  {
    current_potential_function_info = blocks[["potential_function"]][[potential_function_number]]

    current_potential_function_names = names(current_potential_function_info)

    if (block_name %in% ilike_potential_function_types)
    {
      # potential_function is complete
      if ( ("potential_function" %in% names(current_potential_function_info)) && (block_name=="potential_function") )
      {
        if (print_block_ends)
        {
          print_potential_function_info(potential_function_number,blocks,line_counter-1)
        }
        potential_function_number = potential_function_number + 1
      }

      # If any of the existing parts of the potential_function are of a completely different type to the block_name then make a new potential_function.
      all_other_names = setdiff(all_names,ilike_potential_function_types)
      for (i in 1:length(current_potential_function_names))
      {
        if ( current_potential_function_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_potential_function_info(potential_function_number,blocks,line_counter-1)
          }
          potential_function_number = potential_function_number + 1
          break
        }
      }
    }
    else if (block_name %in% custom_potential_function_types)
    {
      # potential_function is complete
      if ( ("evaluate_log_potential_function" %in% names(current_potential_function_info)) && (block_name=="evaluate_log_potential_function") )
      {
        if (print_block_ends)
        {
          print_potential_function_info(potential_function_number,blocks,line_counter-1)
        }
        potential_function_number = potential_function_number + 1
      }

      # If any of the existing parts of the potential_function are of a completely different type to the block_name then make a new potential_function.
      all_other_names = setdiff(all_names,custom_potential_function_types)
      for (i in 1:length(current_potential_function_names))
      {
        if ( current_potential_function_names[i] %in% all_other_names)
        {
          if (print_block_ends)
          {
            print_potential_function_info(potential_function_number,blocks,line_counter-1)
          }
          potential_function_number = potential_function_number + 1
          break
        }
      }
    }
    else
    {
      stop(paste("Invalid block: ",block_name,'.',sep=""))
    }
  }
  else
  {
    potential_function_number = potential_function_number + 1
  }

  return(potential_function_number)
}

data_processing = function(data_number,line_counter,print_block_ends)
{
  if (data_number!=0)
  {
    stop(paste("Invalid file: line ",line_counter,', data already specified.',sep=""))
  }
  data_number = data_number + 1
  return(data_number)
}

is_proposal_processing = function(is_proposal_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current is_proposal, or a new one?

  # Get the current is_proposal info.
  if ("is_proposal" %in% names(blocks))
  {
    current_is_proposal_info = blocks[["is_proposal"]][[is_proposal_number]]

    if ("is_proposal" %in% names(current_is_proposal_info))
    {
      # is_proposal is complete
      if (print_block_ends)
      {
        print_is_proposal_info(is_proposal_number,blocks,line_counter-1)
      }
      is_proposal_number = is_proposal_number + 1
    }
    else if ( ("evaluate_log_is_proposal" %in% names(current_is_proposal_info)) || ("simulate_is_proposal" %in% names(current_is_proposal_info)) )
    {
      # is_proposal is complete
      if ( ("evaluate_log_is_proposal" %in% names(current_is_proposal_info)) && ("simulate_is_proposal" %in% names(current_is_proposal_info)) )
      {
        if (print_block_ends)
        {
          print_is_proposal_info(is_proposal_number,blocks,line_counter-1)
        }
        is_proposal_number = is_proposal_number + 1
      }

      if (block_name=="is_proposal")
      {
        stop(paste("Invalid file: line ",line_counter,', is_proposal specified, but previous importance proposal block is incomplete (did you specify both evaluate_log_is_proposal and simulate_is_proposal?)',sep=""))
      }

    }
  }
  else
  {
    is_proposal_number = is_proposal_number + 1
  }

  return(is_proposal_number)
}

mh_proposal_processing = function(mh_proposal_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current mh_proposal, or a new one?

  # Get the current mh_proposal info.
  if ("mh_proposal" %in% names(blocks))
  {
    current_mh_proposal_info = blocks[["mh_proposal"]][[mh_proposal_number]]

    # A factor index block that follows a complete proposal belongs to that
    # proposal, so it does not start a new one.
    if ( ("mh_proposal" %in% names(current_mh_proposal_info)) && !(block_name %in% c("mh_factor_index","mh_cut_factor_index","mh_adaptor","adapt_mh_proposal")) )
    {
      # mh_proposal is complete
      if (print_block_ends)
      {
        print_mh_proposal_info(mh_proposal_number,blocks,line_counter-1)
      }
      mh_proposal_number = mh_proposal_number + 1
    }
    else if ( ("evaluate_log_mh_proposal" %in% names(current_mh_proposal_info)) || ("simulate_mh_proposal" %in% names(current_mh_proposal_info)) || ("mh_transform" %in% names(current_mh_proposal_info)) || ("mh_inverse_transform" %in% names(current_mh_proposal_info)) || ("mh_transform_jacobian_matrix" %in% names(current_mh_proposal_info)) )
    {
      if ( ("mh_transform" %in% names(current_mh_proposal_info)) || ("mh_inverse_transform" %in% names(current_mh_proposal_info)) || ("mh_transform_jacobian_matrix" %in% names(current_mh_proposal_info)) )
      {
        # mh_proposal is complete
        if ( ("evaluate_log_mh_proposal" %in% names(current_mh_proposal_info)) && ("simulate_mh_proposal" %in% names(current_mh_proposal_info)) && ("mh_transform" %in% names(current_mh_proposal_info)) && ("mh_inverse_transform" %in% names(current_mh_proposal_info)) && ("mh_transform_jacobian_matrix" %in% names(current_mh_proposal_info)) )
        {
          if (print_block_ends)
          {
            print_mh_proposal_info(mh_proposal_number,blocks,line_counter-1)
          }
          mh_proposal_number = mh_proposal_number + 1
        }
      }
      else
      {
        # mh_proposal is complete
        if ( ("evaluate_log_mh_proposal" %in% names(current_mh_proposal_info)) && ("simulate_mh_proposal" %in% names(current_mh_proposal_info)) && !(block_name %in% c("mh_factor_index","mh_cut_factor_index","mh_adaptor","adapt_mh_proposal")) )
        {
          if (print_block_ends)
          {
            print_mh_proposal_info(mh_proposal_number,blocks,line_counter-1)
          }
          mh_proposal_number = mh_proposal_number + 1
        }
      }

      if (block_name=="mh_proposal")
      {
        stop(paste("Invalid file: line ",line_counter,', mh_proposal specified, but previous mh proposal block is incomplete (did you specify both evaluate_log_mh_proposal and simulate_mh_proposal, and if proposing on a transformed space, the transform, inverse transform and jacobian_matrix?)',sep=""))
      }

    }
  }
  else
  {
    mh_proposal_number = mh_proposal_number + 1
  }

  return(mh_proposal_number)
}

unadjusted_proposal_processing = function(unadjusted_proposal_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current unadjusted_proposal, or a new one?

  # Get the current unadjusted_proposal info.
  if ("unadjusted_proposal" %in% names(blocks))
  {
    current_unadjusted_proposal_info = blocks[["unadjusted_proposal"]][[unadjusted_proposal_number]]

    # A factor index block that follows a complete proposal belongs to that
    # proposal, so it does not start a new one.
    if ( ("unadjusted_proposal" %in% names(current_unadjusted_proposal_info)) && !(block_name %in% c("unadjusted_factor_index","unadjusted_cut_factor_index")) )
    {
      # unadjusted_proposal is complete

      if (print_block_ends)
      {
        print_unadjusted_proposal_info(unadjusted_proposal_number,blocks,line_counter-1)
      }

      unadjusted_proposal_number = unadjusted_proposal_number + 1
    }
    else if ( ("simulate_unadjusted_proposal" %in% names(current_unadjusted_proposal_info)) || ("unadjusted_transform" %in% names(current_unadjusted_proposal_info)) || ("unadjusted_inverse_transform" %in% names(current_unadjusted_proposal_info)) || ("unadjusted_transform_jacobian_matrix" %in% names(current_unadjusted_proposal_info)) )
    {
      if ( ("unadjusted_transform" %in% names(current_unadjusted_proposal_info)) || ("unadjusted_inverse_transform" %in% names(current_unadjusted_proposal_info)) || ("unadjusted_transform_jacobian_matrix" %in% names(current_unadjusted_proposal_info)) )
      {
        # unadjusted_proposal is complete
        if ( ("simulate_unadjusted_proposal" %in% names(current_unadjusted_proposal_info)) && ("unadjusted_transform" %in% names(current_unadjusted_proposal_info)) && ("unadjusted_inverse_transform" %in% names(current_unadjusted_proposal_info)) && ("unadjusted_transform_jacobian_matrix" %in% names(current_unadjusted_proposal_info)) )
        {
          if (print_block_ends)
          {
            print_unadjusted_proposal_info(unadjusted_proposal_number,blocks,line_counter-1)
          }
          unadjusted_proposal_number = unadjusted_proposal_number + 1
        }
      }
      else
      {
        # unadjusted_proposal is complete
        if ( ("simulate_unadjusted_proposal" %in% names(current_unadjusted_proposal_info)) && !(block_name %in% c("unadjusted_factor_index","unadjusted_cut_factor_index")) )
        {
          if (print_block_ends)
          {
            print_unadjusted_proposal_info(unadjusted_proposal_number,blocks,line_counter-1)
          }
          unadjusted_proposal_number = unadjusted_proposal_number + 1
        }
      }

      if (block_name=="unadjusted_proposal")
      {
        stop(paste("Invalid file: line ",line_counter,', unadjusted_proposal specified, but previous proposal block is incomplete (if proposing on a transformed space did you specify the transform, inverse transform and jacobian_matrix?)',sep=""))
      }

    }
  }
  else
  {
    unadjusted_proposal_number = unadjusted_proposal_number + 1
  }

  return(unadjusted_proposal_number)
}

imh_proposal_processing = function(imh_proposal_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current imh_proposal, or a new one?

  # Get the current imh_proposal info.
  if ("imh_proposal" %in% names(blocks))
  {
    current_imh_proposal_info = blocks[["imh_proposal"]][[imh_proposal_number]]

    # A factor index block that follows a complete proposal belongs to that
    # proposal, so it does not start a new one.
    if ( ("imh_proposal" %in% names(current_imh_proposal_info)) && !(block_name %in% c("imh_factor_index","imh_cut_factor_index")) )
    {
      # imh_proposal is complete
      if (print_block_ends)
      {
        print_imh_proposal_info(imh_proposal_number,blocks,line_counter-1)
      }
      imh_proposal_number = imh_proposal_number + 1
    }
    else if ( ("evaluate_log_imh_proposal" %in% names(current_imh_proposal_info)) || ("simulate_imh_proposal" %in% names(current_imh_proposal_info)) || ("imh_transform" %in% names(current_imh_proposal_info)) || ("imh_inverse_transform" %in% names(current_imh_proposal_info)) || ("imh_transform_jacobian_matrix" %in% names(current_imh_proposal_info)) )
    {
      if ( ("imh_transform" %in% names(current_imh_proposal_info)) || ("imh_inverse_transform" %in% names(current_imh_proposal_info)) || ("imh_transform_jacobian_matrix" %in% names(current_imh_proposal_info)) )
      {
        # imh_proposal is complete
        if ( ("evaluate_log_imh_proposal" %in% names(current_imh_proposal_info)) && ("simulate_imh_proposal" %in% names(current_imh_proposal_info)) && ("imh_transform" %in% names(current_imh_proposal_info)) && ("imh_inverse_transform" %in% names(current_imh_proposal_info)) && ("imh_transform_jacobian_matrix" %in% names(current_imh_proposal_info)) )
        {
          if (print_block_ends)
          {
            print_imh_proposal_info(imh_proposal_number,blocks,line_counter-1)
          }
          imh_proposal_number = imh_proposal_number + 1
        }
      }
      else
      {
        # imh_proposal is complete
        if ( ("evaluate_log_imh_proposal" %in% names(current_imh_proposal_info)) && ("simulate_imh_proposal" %in% names(current_imh_proposal_info)) && !(block_name %in% c("imh_factor_index","imh_cut_factor_index")) )
        {
          if (print_block_ends)
          {
            print_imh_proposal_info(imh_proposal_number,blocks,line_counter-1)
          }
          imh_proposal_number = imh_proposal_number + 1
        }
      }

      if (block_name=="imh_proposal")
      {
        stop(paste("Invalid file: line ",line_counter,', imh_proposal specified, but previous importance proposal block is incomplete (did you specify both evaluate_log_imh_proposal and simulate_imh_proposaland if proposing on a transformed space, the transform, inverse transform and jacobian_matrix?)',sep=""))
      }

    }
  }
  else
  {
    imh_proposal_number = imh_proposal_number + 1
  }

  return(imh_proposal_number)
}

m_proposal_processing = function(m_proposal_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current m_proposal, or a new one?

  # Get the current m_proposal info.
  if ("m_proposal" %in% names(blocks))
  {
    current_m_proposal_info = blocks[["m_proposal"]][[m_proposal_number]]

    # A factor index block that follows a complete proposal belongs to that
    # proposal, so it does not start a new one.
    if ( ("m_proposal" %in% names(current_m_proposal_info)) && !(block_name %in% c("m_factor_index","m_cut_factor_index","m_adaptor","adapt_m_proposal")) )
    {
      # m_proposal is complete
      if (print_block_ends)
      {
        print_m_proposal_info(m_proposal_number,blocks,line_counter-1)
      }
      m_proposal_number = m_proposal_number + 1
    }
    else if ( ("simulate_m_proposal" %in% names(current_m_proposal_info)) || ("m_transform" %in% names(current_m_proposal_info)) || ("m_inverse_transform" %in% names(current_m_proposal_info)) || ("m_transform_jacobian_matrix" %in% names(current_m_proposal_info)) )
    {
      if ( ("m_transform" %in% names(current_m_proposal_info)) || ("m_inverse_transform" %in% names(current_m_proposal_info)) || ("m_transform_jacobian_matrix" %in% names(current_m_proposal_info)) )
      {
        # m_proposal is complete
        if ( ("simulate_m_proposal" %in% names(current_m_proposal_info)) && ("m_transform" %in% names(current_m_proposal_info)) && ("m_inverse_transform" %in% names(current_m_proposal_info)) && ("m_transform_jacobian_matrix" %in% names(current_m_proposal_info)) )
        {
          if (print_block_ends)
          {
            print_m_proposal_info(m_proposal_number,blocks,line_counter-1)
          }
          m_proposal_number = m_proposal_number + 1
        }
      }
      else
      {
        # m_proposal is complete
        if ( ("simulate_m_proposal" %in% names(current_m_proposal_info)) && !(block_name %in% c("m_factor_index","m_cut_factor_index","m_adaptor","adapt_m_proposal")) )
        {
          if (print_block_ends)
          {
            print_m_proposal_info(m_proposal_number,blocks,line_counter-1)
          }
          m_proposal_number = m_proposal_number + 1
        }
      }

      if (block_name=="m_proposal")
      {
        stop(paste("Invalid file: line ",line_counter,', m_proposal specified, but previous importance proposal block is incomplete (did you specify simulate_m_proposal,and if proposing on a transformed space, the transform, inverse transform and jacobian_matrix?)',sep=""))
      }

    }
  }
  else
  {
    m_proposal_number = m_proposal_number + 1
  }

  return(m_proposal_number)
}

transition_proposal_processing = function(transition_proposal_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current transition_proposal, or a new one?

  # Get the current transition_proposal info.
  if ("transition_proposal" %in% names(blocks))
  {
    current_transition_proposal_info = blocks[["transition_proposal"]][[transition_proposal_number]]

    if ("transition_proposal" %in% names(current_transition_proposal_info))
    {
      # transition_proposal is complete
      if (print_block_ends)
      {
        print_transition_proposal_info(transition_proposal_number,blocks,line_counter-1)
      }
      transition_proposal_number = transition_proposal_number + 1
    }
    else if ( ("evaluate_log_transition_proposal" %in% names(current_transition_proposal_info)) || ("simulate_transition_proposal" %in% names(current_transition_proposal_info)) )
    {
      # transition_proposal is complete
      if ( ("evaluate_log_transition_proposal" %in% names(current_transition_proposal_info)) && ("simulate_transition_proposal" %in% names(current_transition_proposal_info)) )
      {
        if (print_block_ends)
        {
          print_transition_proposal_info(transition_proposal_number,blocks,line_counter-1)
        }
        transition_proposal_number = transition_proposal_number + 1
      }

      if (block_name=="transition_proposal")
      {
        stop(paste("Invalid file: line ",line_counter,', transition_proposal specified, but previous transition proposal block is incomplete (did you specify both evaluate_log_transition_proposal and simulate_transition_proposal?)',sep=""))
      }

    }
  }
  else
  {
    transition_proposal_number = transition_proposal_number + 1
  }

  return(transition_proposal_number)
}

enk_transform_processing = function(enk_transform_number,blocks,block_name,line_counter,print_block_ends)
{
  # Is this a continuation of the current enk_transform, or a new one?

  # Get the current enk_transform info.
  if ("enk_transform" %in% names(blocks))
  {
    current_enk_transform_info = blocks[["enk_transform"]][[enk_transform_number]]

    if ("enk_transform" %in% names(current_enk_transform_info))
    {
      # enk_transform is complete
      if (print_block_ends)
      {
        print_enk_transform_info(enk_transform_number,blocks,line_counter-1)
      }
      enk_transform_number = enk_transform_number + 1
    }
    else if ( ("enk_transform" %in% names(current_enk_transform_info)) || ("enk_inverse_transform" %in% names(current_enk_transform_info)) )
    {
      # enk_transform is complete
      if ( ("enk_transform" %in% names(current_enk_transform_info)) && ("enk_inverse_transform" %in% names(current_enk_transform_info)) )
      {
        if (print_block_ends)
        {
          print_enk_transform_info(enk_transform_number,blocks,line_counter-1)
        }
        enk_transform_number = enk_transform_number + 1
      }

      if (block_name=="enk_transform")
      {
        stop(paste("Invalid file: line ",line_counter,', enk_transform specified, but previous importance proposal block is incomplete (did you specify both enk_transform and enk_inverse_transform?)',sep=""))
      }

    }
  }
  else
  {
    enk_transform_number = enk_transform_number + 1
  }

  return(enk_transform_number)
}

reinforce_gradient_processing = function(reinforce_gradient_number,blocks,block_name,line_counter,print_block_ends)
{
  # if (reinforce_gradient_number!=0)
  # {
  #   stop(paste("Invalid file: line ",line_counter,', reinforce_gradient already specified.',sep=""))
  # }
  if (reinforce_gradient_number>0)
  {
    if (print_block_ends)
    {
      print_reinforce_gradient_info(reinforce_gradient_number,blocks,line_counter-1)
    }
  }
  reinforce_gradient_number = reinforce_gradient_number + 1
  return(reinforce_gradient_number)
}

method_processing = function(method_number,blocks,block_name,line_counter,print_block_ends)
{
  # if (method_number!=0)
  # {
  #   stop(paste("Invalid file: line ",line_counter,', method already specified.',sep=""))
  # }
  if (method_number>0)
  {
    if (print_block_ends)
    {
      print_method_info(method_number,blocks,line_counter-1)
    }
  }
  method_number = method_number + 1
  return(method_number)
}

print_factor_info = function(factor_index,blocks,line_counter)
{
  factor_info_string = ""
  last_factor_names = names(blocks[["factor"]][[factor_index]])
  for (j in 1:length(last_factor_names))
  {
    if (!grepl("XPtr",last_factor_names[j]))
      factor_info_string = paste(factor_info_string,last_factor_names[j],sep=", ")
  }
  if (nchar(factor_info_string)>2)
  {
    factor_info_string = substr(factor_info_string,3,nchar(factor_info_string))
  }
  message(paste('Factor ends on line ',line_counter,'. Contains ',factor_info_string,'.',sep = ""))
}

print_transition_model_info = function(transition_model_index,blocks,line_counter)
{
  transition_model_info_string = ""
  last_transition_model_names = names(blocks[["transition_model"]][[transition_model_index]])
  for (j in 1:length(last_transition_model_names))
  {
    if (!grepl("XPtr",last_transition_model_names[j]))
      transition_model_info_string = paste(transition_model_info_string,last_transition_model_names[j],sep=", ")
  }
  if (nchar(transition_model_info_string)>2)
  {
    transition_model_info_string = substr(transition_model_info_string,3,nchar(transition_model_info_string))
  }
  message(paste('Transition model ends on line ',line_counter,'. Contains ',transition_model_info_string,'.',sep = ""))
}

print_potential_function_info = function(potential_function_index,blocks,line_counter)
{
  potential_function_info_string = ""
  last_potential_function_names = names(blocks[["potential_function"]][[potential_function_index]])
  for (j in 1:length(last_potential_function_names))
  {
    if (!grepl("XPtr",last_potential_function_names[j]))
      potential_function_info_string = paste(potential_function_info_string,last_potential_function_names[j],sep=", ")
  }
  if (nchar(potential_function_info_string)>2)
  {
    potential_function_info_string = substr(potential_function_info_string,3,nchar(potential_function_info_string))
  }
  message(paste('Potential function ends on line ',line_counter,'. Contains ',potential_function_info_string,'.',sep = ""))
}

print_is_proposal_info = function(is_proposal_index,blocks,line_counter)
{
  is_proposal_info_string = ""
  last_is_proposal_names = names(blocks[["is_proposal"]][[is_proposal_index]])
  for (j in 1:length(last_is_proposal_names))
  {
    if (!grepl("XPtr",last_is_proposal_names[j]))
      is_proposal_info_string = paste(is_proposal_info_string,last_is_proposal_names[j],sep=", ")
  }
  if (nchar(is_proposal_info_string)>2)
  {
    is_proposal_info_string = substr(is_proposal_info_string,3,nchar(is_proposal_info_string))
  }
  message(paste('is_proposal ends on line ',line_counter,'. Contains ',is_proposal_info_string,'.',sep = ""))
}

print_mh_proposal_info = function(mh_proposal_index,blocks,line_counter)
{
  mh_proposal_info_string = ""
  last_mh_proposal_names = names(blocks[["mh_proposal"]][[mh_proposal_index]])
  for (j in 1:length(last_mh_proposal_names))
  {
    if (!grepl("XPtr",last_mh_proposal_names[j]))
      mh_proposal_info_string = paste(mh_proposal_info_string,last_mh_proposal_names[j],sep=", ")
  }
  if (nchar(mh_proposal_info_string)>2)
  {
    mh_proposal_info_string = substr(mh_proposal_info_string,3,nchar(mh_proposal_info_string))
  }
  message(paste('mh_proposal ends on line ',line_counter,'. Contains ',mh_proposal_info_string,'.',sep = ""))
}

print_unadjusted_proposal_info = function(unadjusted_proposal_index,blocks,line_counter)
{
  unadjusted_proposal_info_string = ""
  last_unadjusted_proposal_names = names(blocks[["unadjusted_proposal"]][[unadjusted_proposal_index]])
  for (j in 1:length(last_unadjusted_proposal_names))
  {
    if (!grepl("XPtr",last_unadjusted_proposal_names[j]))
      unadjusted_proposal_info_string = paste(unadjusted_proposal_info_string,last_unadjusted_proposal_names[j],sep=", ")
  }
  if (nchar(unadjusted_proposal_info_string)>2)
  {
    unadjusted_proposal_info_string = substr(unadjusted_proposal_info_string,3,nchar(unadjusted_proposal_info_string))
  }
  message(paste('unadjusted_proposal ends on line ',line_counter,'. Contains ',unadjusted_proposal_info_string,'.',sep = ""))
}

print_imh_proposal_info = function(imh_proposal_index,blocks,line_counter)
{
  imh_proposal_info_string = ""
  last_imh_proposal_names = names(blocks[["imh_proposal"]][[imh_proposal_index]])
  for (j in 1:length(last_imh_proposal_names))
  {
    if (!grepl("XPtr",last_imh_proposal_names[j]))
      imh_proposal_info_string = paste(imh_proposal_info_string,last_imh_proposal_names[j],sep=", ")
  }
  if (nchar(imh_proposal_info_string)>2)
  {
    imh_proposal_info_string = substr(imh_proposal_info_string,3,nchar(imh_proposal_info_string))
  }
  message(paste('imh_proposal ends on line ',line_counter,'. Contains ',imh_proposal_info_string,'.',sep = ""))
}

print_m_proposal_info = function(m_proposal_index,blocks,line_counter)
{
  m_proposal_info_string = ""
  last_m_proposal_names = names(blocks[["m_proposal"]][[m_proposal_index]])
  for (j in 1:length(last_m_proposal_names))
  {
    if (!grepl("XPtr",last_m_proposal_names[j]))
      m_proposal_info_string = paste(m_proposal_info_string,last_m_proposal_names[j],sep=", ")
  }
  if (nchar(m_proposal_info_string)>2)
  {
    m_proposal_info_string = substr(m_proposal_info_string,3,nchar(m_proposal_info_string))
  }
  message(paste('m_proposal ends on line ',line_counter,'. Contains ',m_proposal_info_string,'.',sep = ""))
}

print_transition_proposal_info = function(transition_proposal_index,blocks,line_counter)
{
  transition_proposal_info_string = ""
  last_transition_proposal_names = names(blocks[["transition_proposal"]][[transition_proposal_index]])
  for (j in 1:length(last_transition_proposal_names))
  {
    if (!grepl("XPtr",last_transition_proposal_names[j]))
      transition_proposal_info_string = paste(transition_proposal_info_string,last_transition_proposal_names[j],sep=", ")
  }
  if (nchar(transition_proposal_info_string)>2)
  {
    transition_proposal_info_string = substr(transition_proposal_info_string,3,nchar(transition_proposal_info_string))
  }
  message(paste('transition_proposal ends on line ',line_counter,'. Contains ',transition_proposal_info_string,'.',sep = ""))
}

print_enk_transform_info = function(enk_transform_index,blocks,line_counter)
{
  enk_transform_info_string = ""
  last_enk_transform_names = names(blocks[["enk_transform"]][[enk_transform_index]])
  for (j in 1:length(last_enk_transform_names))
  {
    if (!grepl("XPtr",last_enk_transform_names[j]))
      enk_transform_info_string = paste(enk_transform_info_string,last_enk_transform_names[j],sep=", ")
  }
  if (nchar(enk_transform_info_string)>2)
  {
    enk_transform_info_string = substr(enk_transform_info_string,3,nchar(enk_transform_info_string))
  }
  message(paste('enk_transform ends on line ',line_counter,'. Contains ',enk_transform_info_string,'.',sep = ""))
}

print_reinforce_gradient_info = function(reinforce_gradient_index,blocks,line_counter)
{
  reinforce_gradient_info_string = ""
  last_reinforce_gradient_names = names(blocks[["reinforce_gradient"]][[reinforce_gradient_index]])
  for (j in 1:length(last_reinforce_gradient_names))
  {
    if (!grepl("XPtr",last_reinforce_gradient_names[j]))
      reinforce_gradient_info_string = paste(reinforce_gradient_info_string,last_reinforce_gradient_names[j],sep=", ")
  }
  if (nchar(reinforce_gradient_info_string)>2)
  {
    reinforce_gradient_info_string = substr(reinforce_gradient_info_string,3,nchar(reinforce_gradient_info_string))
  }
  message(paste('reinforce_gradient ends on line ',line_counter,'. Contains ',reinforce_gradient_info_string,'.',sep = ""))
}

print_method_info = function(method_index,blocks,line_counter)
{
  method_info_string = ""
  last_method_names = names(blocks[["method"]][[method_index]])
  for (j in 1:length(last_method_names))
  {
    if (!grepl("XPtr",last_method_names[j]))
      method_info_string = paste(method_info_string,last_method_names[j],sep=", ")
  }
  if (nchar(method_info_string)>2)
  {
    method_info_string = substr(method_info_string,3,nchar(method_info_string))
  }
  message(paste('Method ends on line ',line_counter,'. Contains ',method_info_string,'.',sep = ""))
}

print_data_info = function(data_index,blocks,line_counter)
{
  data_info_string = ""
  last_data_names = names(blocks[["data"]][[data_index]])
  for (j in 1:length(last_data_names))
  {
    if (!grepl("XPtr",last_data_names[j]))
      data_info_string = paste(data_info_string,last_data_names[j],sep=", ")
  }
  if (nchar(data_info_string)>2)
  {
    data_info_string = substr(data_info_string,3,nchar(data_info_string))
  }
  message(paste('data ends on line ',line_counter,'. Contains ',data_info_string,'.',sep = ""))
}

determine_block_type = function(split_block_name,blocks,line_counter,block_type,block_name,factor_number,transition_model_number,potential_function_number,is_proposal_number,mh_proposal_number,unadjusted_proposal_number,imh_proposal_number,m_proposal_number,enk_transform_number,transition_proposal_number,data_number,method_number,print_block_ends)
{
  if (length(split_block_name)==1)
  {
    is_custom = TRUE
    block_name = split_block_name
    block_function = ""
  }
  else if (length(split_block_name)==2)
  {
    is_custom = FALSE
    block_name = split_block_name[1]
    block_function = split_block_name[2]
  }
  else
  {
    stop(paste("Invalid file: line ",line_counter,", invalid function definition (can only have up two parts, separated by commas).",sep=""))
  }

  prior_function_types = c("prior","evaluate_log_prior","simulate_prior","evaluate_gradient_log_prior","evaluate_second_gradient_log_prior")
  custom_likelihood_function_types = c("evaluate_log_likelihood","evaluate_gradient_log_likelihood","evaluate_second_gradient_log_likelihood")
  #file_likelihood_types = c("importance_sample","smc_mcmc_move")
  sbi_likelihood_function_types = c("simulate_data_model","sbi_likelihood","summary_statistics","data_variable")
  linear_gaussian_data_model_types = c("linear_gaussian_data_model","linear_gaussian_data_matrix","linear_gaussian_data_covariance","linear_gaussian_data_variable","linear_gaussian_data_state_variable")
  nonlinear_gaussian_data_model_types = c("nonlinear_gaussian_data_model","nonlinear_gaussian_data_function","nonlinear_gaussian_data_covariance","nonlinear_gaussian_data_variable")
  other_likelihood_function_types = c("algorithmic_likelihood")
  factor_function_types = c(prior_function_types,custom_likelihood_function_types,sbi_likelihood_function_types,linear_gaussian_data_model_types,nonlinear_gaussian_data_model_types,other_likelihood_function_types)
  ilike_transition_model_types = c("transition_model")
  linear_gaussian_transition_model_types = c("linear_gaussian_transition_model","linear_gaussian_transition_matrix","linear_gaussian_transition_covariance","linear_gaussian_transition_variable")
  nonlinear_gaussian_transition_model_types = c("nonlinear_gaussian_transition_model","nonlinear_gaussian_transition_function","nonlinear_gaussian_transition_covariance","nonlinear_gaussian_transition_variable")
  custom_transition_model_types = c("simulate_transition_model","evaluate_log_transition_model","evaluate_gradient_log_transition_model")
  transition_model_types = c(ilike_transition_model_types,linear_gaussian_transition_model_types,nonlinear_gaussian_transition_model_types,custom_transition_model_types)
  custom_potential_function_types = c("evaluate_log_potential_function")
  ilike_potential_function_types = c("potential_function")
  potential_function_types = c(custom_potential_function_types,ilike_potential_function_types)
  data_function_types = c("data")
  is_proposal_types = c("simulate_is_proposal","evaluate_log_is_proposal","is_proposal")
  mh_proposal_types = c("simulate_mh_proposal","evaluate_log_mh_proposal","mh_proposal","mh_transform","mh_inverse_transform","mh_transform_jacobian_matrix","mh_factor_index","mh_cut_factor_index","mh_adaptor","adapt_mh_proposal")
  unadjusted_proposal_types = c("simulate_unadjusted_proposal","unadjusted_proposal","unadjusted_transform","unadjusted_inverse_transform","unadjusted_transform_jacobian_matrix","unadjusted_factor_index","unadjusted_cut_factor_index")
  imh_proposal_types = c("simulate_imh_proposal","evaluate_log_imh_proposal","imh_proposal","imh_transform","imh_inverse_transform","imh_transform_jacobian_matrix","imh_factor_index","imh_cut_factor_index")
  m_proposal_types = c("simulate_m_proposal","m_proposal","m_transform","m_inverse_transform","m_transform_jacobian_matrix","m_factor_index","m_cut_factor_index","m_adaptor","adapt_m_proposal")
  transition_proposal_types = c("simulate_transition_proposal","evaluate_log_transition_proposal")
  enk_transform_types = c("enk_transform","enk_inverse_transform")
  #reinforce_gradient = c("reinforce_gradient")
  method_function_types = c("mcmc_weights","mcmc_termination","adaptive_resampling","adaptive_target","smc_termination","smc_sequence","enk_sequence","reinforce_gradient","enk_likelihood_index","enk_shifter","ssm")

  # an smc_adaptor belongs to the proposal just before it, whatever its type
  # (adaptation of that proposal from the SMC particles, dev/plan.md 3.2, B2)
  if (block_name=="smc_adaptor")
  {
    if (!(block_type %in% c("mh_proposal","m_proposal","unadjusted_proposal","imh_proposal")))
      stop(paste("Invalid file: line ",line_counter,", an smc_adaptor block must follow the MCMC proposal it adapts.",sep=""))
    if (is_custom)
      stop(paste("Invalid file: line ",line_counter,", smc_adaptor takes an ilike function (e.g. /***smc_adaptor,ilike::gaussian(theta)***/).",sep=""))
    number_to_pass_to_extract_block = switch(block_type,
                                             mh_proposal = mh_proposal_number,
                                             m_proposal = m_proposal_number,
                                             unadjusted_proposal = unadjusted_proposal_number,
                                             imh_proposal = imh_proposal_number)
    return(list(block_type,
                number_to_pass_to_extract_block,
                block_name,
                is_custom,
                block_function,
                factor_number,
                transition_model_number,
                potential_function_number,
                is_proposal_number,
                mh_proposal_number,
                unadjusted_proposal_number,
                imh_proposal_number,
                m_proposal_number,
                enk_transform_number,
                transition_proposal_number,
                data_number,
                method_number))
  }

  # (IF5 (a), 2026-12-03) blocks that no algorithm reads: potential functions
  # and user-written proposal and EnK transforms are parsed here but nothing in
  # the engine uses them, so a file with them ran as if they were absent;
  # refused instead
  unused_types = c(potential_function_types, enk_transform_types,
                   grep("_(transform|inverse_transform|transform_jacobian_matrix)$",
                        c(mh_proposal_types, unadjusted_proposal_types, imh_proposal_types, m_proposal_types), value = TRUE))
  if (block_name %in% unused_types)
    stop(paste("Block ", block_name, ", line number ", line_counter, ": potential functions and user-written proposal or EnK ",
               "transforms are not used by any algorithm (they would be ignored), so they are refused. Built-in transforms are ",
               "available in the ilike language (transform = auto, log(x), logit(x), ...).", sep = ""), call. = FALSE)

  # distinguish between factor, data, etc
  if (block_name %in% factor_function_types)
  {
    block_type = "factor"
    factor_number = factor_processing(factor_number,blocks,block_name,prior_function_types,custom_likelihood_function_types,sbi_likelihood_function_types,linear_gaussian_data_model_types,nonlinear_gaussian_data_model_types,other_likelihood_function_types,line_counter,print_block_ends)
    number_to_pass_to_extract_block = factor_number
  }
  else if (block_name %in% transition_model_types)
  {
    block_type = "transition_model"
    transition_model_number = transition_model_processing(transition_model_number,blocks,block_name,ilike_transition_model_types,linear_gaussian_transition_model_types,nonlinear_gaussian_transition_model_types,custom_transition_model_types,line_counter,print_block_ends)
    number_to_pass_to_extract_block = transition_model_number
  }
  else if (block_name %in% potential_function_types)
  {
    block_type = "potential_function"
    potential_function_number = potential_function_processing(potential_function_number,blocks,block_name,custom_potential_function_types,ilike_potential_function_types,line_counter,print_block_ends)
    number_to_pass_to_extract_block = potential_function_number
  }
  else if (block_name %in% data_function_types)
  {
    block_type = "data"
    data_number = data_processing(data_number,line_counter,print_block_ends)
    number_to_pass_to_extract_block = data_number
  }
  else if (block_name %in% is_proposal_types)
  {
    block_type = "is_proposal"
    is_proposal_number = is_proposal_processing(is_proposal_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = is_proposal_number
  }
  else if (block_name %in% mh_proposal_types)
  {
    block_type = "mh_proposal"
    mh_proposal_number = mh_proposal_processing(mh_proposal_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = mh_proposal_number
  }
  else if (block_name %in% unadjusted_proposal_types)
  {
    block_type = "unadjusted_proposal"
    unadjusted_proposal_number = unadjusted_proposal_processing(unadjusted_proposal_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = unadjusted_proposal_number
  }
  else if (block_name %in% imh_proposal_types)
  {
    block_type = "imh_proposal"
    imh_proposal_number = imh_proposal_processing(imh_proposal_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = imh_proposal_number
  }
  else if (block_name %in% m_proposal_types)
  {
    block_type = "m_proposal"
    m_proposal_number = m_proposal_processing(m_proposal_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = m_proposal_number
  }
  else if (block_name %in% enk_transform_types)
  {
    block_type = "enk_transform"
    enk_transform_number = enk_transform_processing(enk_transform_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = enk_transform_number
  }
  else if (block_name %in% transition_proposal_types)
  {
    block_type = "transition_proposal"
    transition_proposal_number = transition_proposal_processing(transition_proposal_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = transition_proposal_number
  }
  #else if (block_name %in% reinforce_gradient_types)
  #{
  #  block_type = "reinforce_gradient"
  #  reinforce_gradient_number = reinforce_gradient_processing(reinforce_gradient_number,blocks,block_name,line_counter,print_block_ends)
  #  number_to_pass_to_extract_block = reinforce_gradient_number
  #}
  else if (block_name %in% method_function_types)
  {
    block_type = "method"
    method_number = method_processing(method_number,blocks,block_name,line_counter,print_block_ends)
    number_to_pass_to_extract_block = method_number
  }
  else
  {
    stop(paste("Invalid file: line ",line_counter,', function type "',block_name,'" unknown.',sep=""))
  }

  return(list(block_type,
              number_to_pass_to_extract_block,
              block_name,
              is_custom,
              block_function,
              factor_number,
              transition_model_number,
              potential_function_number,
              is_proposal_number,
              mh_proposal_number,
              unadjusted_proposal_number,
              imh_proposal_number,
              m_proposal_number,
              enk_transform_number,
              transition_proposal_number,
              data_number,
              method_number))
}

get_parameters_output_function_body <- function(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
{
  if (output_variable=="")
  {
    #stop(paste("Block ",block_name,", line number ",line_counter,": no output variables specified, need output_variable=some_function(...).",sep=""))

    if (R_functions==TRUE)
    {
      function_body = paste('function(',R_args,') { return(',R_function_name,'(',R_function_arguments_string,'))}',sep="")
    }
    else
    {
      function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); return list_to_parameters(f(',cpp_function_arguments_string,'));',sep="")
    }
  }
  else
  {
    if (R_functions==TRUE)
    {
      function_body = paste('function(',R_args,') { output=list(); output[["',output_variable,'"]] = ',R_function_name,'(',R_function_arguments_string,'); return(output)}',sep="")
    }
    else
    {
      function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); Function as_matrix("as.matrix"); Parameters output; output["',output_variable,'"] = Rcpp::as<arma::mat>(NumericMatrix(as_matrix(f(',cpp_function_arguments_string,')))); return output;',sep="")
    }
  }

  return(function_body)
}

get_double_output_function_body <- function(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
{
  if (R_functions==TRUE)
  {
    function_body = paste('function(',R_args,') { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
  }
  else
  {
    function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); ','return NumericVector(f(',cpp_function_arguments_string,'))[0];',sep="")
  }

  return(function_body)
}

get_matrix_output_function_body <- function(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
{
  if (R_functions==TRUE)
  {
    function_body = paste('function(',R_args,') { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
  }
  else
  {
    function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); Function as_matrix("as.matrix"); ','NumericMatrix num_mat = NumericMatrix(as_matrix(f(',cpp_function_arguments_string,'))); return arma::mat(num_mat.begin(), num_mat.nrow(), num_mat.ncol(), true);',sep="")
  }

  return(function_body)
}

get_list_output_function_body <- function(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
{
  if (R_functions==TRUE)
  {
    function_body = paste('function(',R_args,') { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
  }
  else
  {
    function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); ','List list = List(f(',cpp_function_arguments_string,')); return list;',sep="")
  }

  return(function_body)
}

get_string_output_function_body <- function(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
{
  if (R_functions==TRUE)
  {
    function_body = paste('function(',R_args,') { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
  }
  else
  {
    function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); ','return Rcpp::as<std::string>(f(',cpp_function_arguments_string,'));',sep="")
  }

  return(function_body)
}

# The parameter list of the (first) C++ function in block_code, as a vector
# of declarations, ignoring comments.
cpp_function_parameter_list <- function(block_code)
{
  code = paste(block_code, collapse = "\n")
  code = gsub("/\\*.*?\\*/", "", code, perl = TRUE)
  code = gsub("//[^\n]*", "", code, perl = TRUE)
  chars = strsplit(code, "")[[1]]
  open = which(chars == "(")
  if (length(open) == 0)
    return(NULL)
  depth = 0
  for (k in open[1]:length(chars))
  {
    if (chars[k] == "(") depth = depth + 1
    if (chars[k] == ")") depth = depth - 1
    if (depth == 0)
    {
      inside = if (k - 1 >= open[1] + 1) paste(chars[(open[1]+1):(k-1)], collapse = "") else ""
      inside = trimws(inside)
      if (inside == "" || inside == "void")
        return(character(0))
      return(trimws(strsplit(inside, ",")[[1]]))
    }
  }
  return(NULL)
}

# A parameter declaration reduced to its type: the name and spaces removed,
# and Data written as Parameters (Data is a typedef of Parameters).
cpp_parameter_type <- function(declaration)
{
  type = sub("[A-Za-z_][A-Za-z0-9_]*\\s*$", "", trimws(declaration))
  type = gsub("\\s+", "", type)
  type = gsub("\\bData\\b", "Parameters", type, perl = TRUE)
  type
}

# Stop with a clear message if a user's C++ function does not have the
# arguments that its block requires (otherwise the generated code fails to
# compile with a compiler error).
check_cpp_function_signature <- function(block_code, expected_arguments, block_name, line_counter, function_name)
{
  user = cpp_function_parameter_list(block_code)
  if (is.null(user))
    return(invisible(NULL))
  expected = if (nchar(trimws(expected_arguments)) == 0) character(0) else trimws(strsplit(expected_arguments, ",")[[1]])
  same = (length(user) == length(expected)) &&
    all(sapply(user, cpp_parameter_type) == sapply(expected, cpp_parameter_type))
  if (!same)
  {
    describe = function(a) if (length(a) == 0) "no arguments" else paste(a, collapse = ", ")
    stop(paste("Block ", block_name, ", line number ", line_counter, ": function ", function_name,
               " has arguments (", describe(user), "), but a ", block_name, " function must have arguments (",
               describe(expected), "). For blocks with several forms, the form is chosen from the argument names ",
               "(parameters, proposed_parameters, proposal_parameters, data).", sep = ""), call. = FALSE)
  }
  invisible(NULL)
}

parameter_types_for_cpp <- function(block_code)
{
  #arguments = regmatches(block_code, gregexpr("\\([^)]+\\)", block_code))[[1]][1]
  #arguments = gsub("\\(|\\)", "", arguments)
  arguments = get_text_between_first_pair_of_matching_parentheses(block_code)
  argument_vector = unlist(strsplit(arguments, ","))

  if (!is.null(argument_vector))
  {
    which_proposed_parameters = matrix(0,length(argument_vector))
    which_parameters = matrix(0,length(argument_vector))
    which_proposal_parameters = matrix(0,length(argument_vector))
    which_data = matrix(0,length(argument_vector))

    for (i in 1:length(argument_vector))
    {

      if (grepl("&", argument_vector[i]))
      {
        after_ampersand = unlist(strsplit(argument_vector[i], "&"))
        parameter_name = trimws(after_ampersand[length(after_ampersand)])
        parameter_name = gsub("\\(|\\)", "", parameter_name)

        if (parameter_name=="proposed_parameters")
        {
          which_proposed_parameters[i] = 1
        }

        if (parameter_name=="parameters")
        {
          which_parameters[i] = 1
        }

        if (parameter_name=="proposal_parameters")
        {
          which_proposal_parameters[i] = 1
        }

        if (parameter_name=="data")
        {
          which_data[i] = 1
        }
      }
    }
  }
  else
  {
    which_proposed_parameters = NULL
    which_parameters = NULL
    which_proposal_parameters = NULL
    which_data = NULL
  }

  return(list(which_proposed_parameters,which_parameters,which_proposal_parameters,which_data))
}

return_types_for_cpp <- function(block_name,line_counter,which_proposed_parameters,which_parameters,which_proposal_parameters,which_data)
{
  proposal_type = 0
  if (block_name=="data")
  {
    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a data function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in a data function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in a data function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a data function.",sep=""))
    }

    return_type = "Data"
    arguments = c()
    #args_for_typedef = ""
    R_args = ""
  }
  else if (block_name=="evaluate_log_prior")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a prior.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "double"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="evaluate_gradient_log_prior")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const std::string &variable"
    arguments[2] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "variable,parameters"
  }
  else if (block_name=="evaluate_second_gradient_log_prior")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const std::string &variable1"
    arguments[2] = "const std::string &variable2"
    arguments[3] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"

    R_args = "variable1,variable2,parameters"
  }
  else if (block_name=="evaluate_log_likelihood")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "double"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    arguments[2] = "const Data &data"
    #args_for_typedef = "const Parameters&"

    R_args = "parameters,data"
  }
  else if (block_name=="evaluate_gradient_log_likelihood")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const std::string &variable"
    arguments[2] = "const Parameters &parameters"
    arguments[3] = "const Data &data"
    #args_for_typedef = "const Parameters&"

    R_args = "variable,parameters,data"
  }
  else if (block_name=="evaluate_second_gradient_log_likelihood")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const std::string &variable1"
    arguments[2] = "const std::string &variable2"
    arguments[3] = "const Parameters &parameters"
    arguments[4] = "const Data &data"
    #args_for_typedef = "const Parameters&"

    R_args = "variable1,variable2,parameters,data"
  }
  else if (block_name=="simulate_prior")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a prior.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "RandomNumberGenerator &rng"
    #args_for_typedef = "RandomNumberGenerator&"

    R_args = ""

  }
  else if (block_name=="evaluate_log_is_proposal")
  {

    if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0)  )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &proposal_parameters"
      arguments[3] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,proposal_parameters,data"
      proposal_type = 4
    }
    else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,data"
      proposal_type = 3
    }
    else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &proposal_parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,proposal_parameters"
      proposal_type = 2
    }
    else
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters"
      proposal_type = 1
    }
  }
  else if (block_name=="simulate_is_proposal")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()

    if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
    {
      arguments = c()
      arguments[1] = "RandomNumberGenerator &rng"
      arguments[2] = "const Parameters &proposal_parameters"
      arguments[3] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposal_parameters,data"

      proposal_type = 4
    }
    else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
    {
      arguments = c()
      arguments[1] = "RandomNumberGenerator &rng"
      arguments[2] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "data"

      proposal_type = 3
    }
    else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
    {
      arguments = c()
      arguments[1] = "RandomNumberGenerator &rng"
      arguments[2] = "const Parameters &proposal_parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "proposal_parameters,data"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      arguments[1] = "RandomNumberGenerator &rng"
      #args_for_typedef = "const Parameters&"
      R_args = ""
      proposal_type = 1
    }
  }
  else if (block_name=="evaluate_log_mh_proposal")
  {
    if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &parameters"
      arguments[3] = "const Parameters &proposal_parameters"
      arguments[4] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,parameters,proposal_parameters,data"

      proposal_type = 4
    }
    else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &parameters"
      arguments[3] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,parameters,data"
      proposal_type = 3
    }
    else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &parameters"
      arguments[3] = "const Parameters &proposal_parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,parameters,proposal_parameters"
      proposal_type = 2
    }
    else
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,parameters"
      proposal_type = 1
    }
  }
  else if (block_name=="simulate_mh_proposal")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }


    return_type = "Parameters"
    arguments = c()

    if (sum(which_parameters)>0)
    {
      if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Parameters &proposal_parameters"
        arguments[4] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,proposal_parameters,data"
        proposal_type = 4
      }
      else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,data"
        proposal_type = 3
      }
      else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Parameters &proposal_parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,proposal_parameters"
        proposal_type = 2
      }
      else
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters"
        proposal_type = 1
      }
    }
    else
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": no parameters used, should this have been specified as simulate_imh_proposal?",sep=""))
    }
  }
  else if (block_name=="simulate_unadjusted_proposal")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()

    if (sum(which_parameters)>0)
    {
      if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Parameters &proposal_parameters"
        arguments[4] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,proposal_parameters,data"
        proposal_type = 4
      }
      else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,data"
        proposal_type = 3
      }
      else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Parameters &proposal_parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,proposal_parameters"
        proposal_type = 2
      }
      else
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters"
        proposal_type = 1
      }
    }
    else
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": no parameters used, should this have been specified as simulate_imh_proposal?",sep=""))
    }
  }
  else if (block_name=="evaluate_log_imh_proposal")
  {
    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &proposal_parameters"
      arguments[3] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,proposal_parameters,data"
      proposal_type = 4
    }
    else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Data &data"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,data"
      proposal_type = 3
    }
    else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      arguments[2] = "const Parameters &proposal_parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "proposed_parameters,proposal_parameters"
      proposal_type = 2
    }
    else
    {
      return_type = "double"
      arguments = c()
      arguments[1] = "const Parameters &proposed_parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 1
    }
  }
  else if (block_name=="simulate_imh_proposal")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()

    if (sum(which_parameters)==0)
    {
      if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &proposal_parameters"
        arguments[3] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "proposal_parameters,data"
        proposal_type = 4
      }
      else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "data"
        proposal_type = 3
      }
      else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &proposal_parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "proposal_parameters"
        proposal_type = 2
      }
      else
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        #args_for_typedef = "const Parameters&"
        R_args = ""
        proposal_type = 1
      }
    }
    else
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": parameters used, should this have been specified as simulate_mh_proposal?",sep=""))
    }
  }
  else if (block_name=="simulate_m_proposal")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()

    if (sum(which_parameters)>0)
    {
      if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Parameters &proposal_parameters"
        arguments[4] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,proposal_parameters,data"
        proposal_type = 4
      }
      else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Data &data"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,data"
        proposal_type = 3
      }
      else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        arguments[3] = "const Parameters &proposal_parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters,proposal_parameters"
        proposal_type = 2
      }
      else
      {
        arguments = c()
        arguments[1] = "RandomNumberGenerator &rng"
        arguments[2] = "const Parameters &parameters"
        #args_for_typedef = "const Parameters&"
        R_args = "parameters"
        proposal_type = 1
      }
    }
    else
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": no parameters used, invalid proposal type?",sep=""))
    }

  }
  else if (block_name=="mcmc_weights")
  {
    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a mcmc_weights function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a mcmc_weights function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "NumericVector"
    arguments = c()
    R_args = ""
  }
  else if (block_name=="enk_likelihood_index")
  {
    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a enk_likelihood_index function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a enk_likelihood_index function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "NumericVector"
    arguments = c()
    R_args = ""
  }
  else if (block_name %in% c("m_factor_index","mh_factor_index","imh_factor_index","unadjusted_factor_index","m_cut_factor_index","mh_cut_factor_index","imh_cut_factor_index","unadjusted_cut_factor_index"))
  {
    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a factor_index function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a factor_index function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "NumericVector"
    arguments = c()
    R_args = ""
  }
  else if (block_name=="simulate_data_model")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a data_model.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Data"
    arguments = c()
    arguments[1] = "RandomNumberGenerator &rng"
    arguments[2] = "const Parameters &parameters"
    #args_for_typedef = "RandomNumberGenerator&"
    R_args = "parameters"
  }
  else if (block_name=="summary_statistics")
  {

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Data"
    arguments = c()
    arguments[1] = "const Data &data"
    #args_for_typedef = "const Parameters&"
    R_args = "data"

  }
  else if (block_name=="nonlinear_gaussian_data_function")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Data"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="simulate_transition_model")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "RandomNumberGenerator &rng"
    arguments[2] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="nonlinear_gaussian_transition_function")
  {
    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="simulate_transition_proposal")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "RandomNumberGenerator &rng"
    arguments[2] = "const Parameters &parameters"
    arguments[3] = "const Data &data"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters,data"

  }
  else if (block_name=="enk_transform")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="enk_inverse_transform")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="linear_gaussian_data_matrix")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      arguments = c()
      arguments[1] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      R_args = ""
      proposal_type = 1
    }

    return_type = "arma::mat"

  }
  else if (block_name=="linear_gaussian_data_covariance")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      arguments = c()
      arguments[1] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      R_args = ""
      proposal_type = 1
    }

    return_type = "arma::mat"
  }
  else if ( (block_name=="linear_gaussian_data_variable") || (block_name=="linear_gaussian_data_state_variable") )
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    arguments = c()
    R_args = ""

    return_type = "std::string"

  }
  else if (block_name=="data_variable")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    arguments = c()
    R_args = ""

    return_type = "std::string"

  }
  else if (block_name=="nonlinear_gaussian_data_covariance")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      arguments = c()
      arguments[1] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      R_args = ""
      proposal_type = 1
    }

    return_type = "arma::mat"
  }
  else if (block_name=="nonlinear_gaussian_data_variable")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    arguments = c()
    R_args = ""

    return_type = "std::string"

  }
  else if (block_name=="linear_gaussian_transition_matrix")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      arguments = c()
      arguments[1] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      R_args = ""
      proposal_type = 1
    }

    return_type = "arma::mat"
  }
  else if (block_name=="linear_gaussian_transition_covariance")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      arguments = c()
      arguments[1] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      R_args = ""
      proposal_type = 1
    }

    return_type = "arma::mat"

  }
  else if (block_name=="linear_gaussian_transition_variable")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    arguments = c()
    R_args = ""

    return_type = "std::string"

  }
  else if (block_name=="nonlinear_gaussian_transition_covariance")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      arguments = c()
      arguments[1] = "const Parameters &parameters"
      #args_for_typedef = "const Parameters&"
      R_args = "parameters"
      proposal_type = 2
    }
    else
    {
      arguments = c()
      R_args = ""
      proposal_type = 1
    }

    return_type = "arma::mat"
  }
  else if (block_name=="nonlinear_gaussian_transition_variable")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
    }

    arguments = c()
    R_args = ""

    return_type = "std::string"

  }
  else if (block_name=="evaluate_log_transition_model")
  {

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    return_type = "double"
    arguments = c()
    arguments[1] = "const Parameters &proposed_parameters"
    arguments[2] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "proposed_parameters,parameters"
  }
  else if (block_name=="evaluate_gradient_log_transition_model")
  {
    # (C375, dev/algorithms/conditional-smc.md E (b)) the gradient of the
    # transition's log density in a variable of parameters (a parameter it
    # reads), as evaluate_gradient_log_prior is to evaluate_log_prior
    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const std::string &variable"
    arguments[2] = "const Parameters &proposed_parameters"
    arguments[3] = "const Parameters &parameters"
    R_args = "variable,proposed_parameters,parameters"
  }
  else if (block_name=="evaluate_log_potential_function")
  {

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "double"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    arguments[2] = "const Data &data"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters,data"
  }
  else if (block_name=="evaluate_log_transition_proposal")
  {

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "double"
    arguments = c()
    arguments[1] = "const Parameters &proposed_parameters"
    arguments[2] = "const Parameters &parameters"
    arguments[3] = "const Data &data"
    #args_for_typedef = "const Parameters&"
    R_args = "proposed_parameters,parameters,data"

  }
  else if (block_name=="m_transform")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="m_inverse_transform")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="m_transform_jacobian_matrix")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="mh_transform")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="mh_inverse_transform")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="mh_transform_jacobian_matrix")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="unadjusted_transform")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="unadjusted_inverse_transform")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"
  }
  else if (block_name=="unadjusted_transform_jacobian_matrix")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="imh_transform")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="imh_inverse_transform")
  {

    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name=="imh_transform_jacobian_matrix")
  {
    if (sum(which_data)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
    }

    if (sum(which_proposed_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
    }

    if (sum(which_proposal_parameters)>0)
    {
      stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
    }

    return_type = "arma::mat"
    arguments = c()
    arguments[1] = "const Parameters &parameters"
    #args_for_typedef = "const Parameters&"
    R_args = "parameters"

  }
  else if (block_name %in% c("adapt_m_proposal","adapt_mh_proposal"))
  {
    # adaptive MCMC (dev/plan.md 3.2): returns H; each proposal parameter
    # named in H moves by gain * H (Andrieu & Thoms 2008, (23))
    return_type = "Parameters"
    arguments = c()
    arguments[1] = "const Parameters &proposal_parameters"
    arguments[2] = "const Parameters &parameters"
    arguments[3] = "const Parameters &proposed_parameters"
    arguments[4] = "const Parameters &new_parameters"
    arguments[5] = "double acceptance_probability"
    R_args = ""
  }
  else
  {
    stop(paste('Block ',block_name,', line number ',line_counter,': block is of unknown type. Did you specify an ilike function? If so, include "ilike::" before the function name.',sep=""))
  }

  args_for_typedef = paste(arguments,collapse=",")

  return(list(return_type,args_for_typedef,R_args,proposal_type))
}

function_name_for_cpp <- function(block_code)
{
  extracted_text = sub("\\(.*", "", block_code)
  split_at_space = strsplit(extracted_text," ")[[1]]
  return(split_at_space[length(split_at_space)])
}

# the lines of the C++ function that returns an R pointer to a function (numbers
# are handed over as std::vector<double>, whichever vector the function returns)
getter_lines <- function(return_type, arguments, name)
{
  if (return_type == "NumericVector")
    return(c("  typedef std::vector<double> (*funcPtr)();", paste0("  return XPtr<funcPtr>(new funcPtr([]() { return ilike::as_numbers(", name, "()); }));")))
  c(paste("  typedef", return_type, "(*funcPtr)(", arguments, ");"), paste("  return XPtr<funcPtr>(new funcPtr(&", name, "));"))
}

extract_block <- function(blocks,block_type,block_name,factor_number,line_counter,block_code,block_function,is_custom,constants,R_functions,external_packages,julia_bin_dir,julia_required_libraries,fileConn,verify_cpp_function_types,nesting_level,keep_temporary_recipe_code,print_block_ends,source_directories=character(0))
{
  # record-only mode, for convert_ilike_file(): note the block as the parser
  # has grouped and numbered it
  if (!is.null(.ilike_env$recorded_blocks))
    record_block(block_type, block_name, factor_number, line_counter, block_code, block_function, is_custom)


  # Get information about the order in which MCMC moves are included.
  if ( (block_type=="mh_proposal") || (block_type=="unadjusted_proposal") || (block_type=="imh_proposal") || (block_type=="m_proposal") )
  {
    # Are we adding to an existing block? If we are not, then we need to add in the information about the order of the new MCMC move.
    if (factor_number>length(blocks[[block_type]]))
    {
      if (block_type=="mh_proposal")
      {
        blocks[["order_of_mcmc"]] = c(blocks[["order_of_mcmc"]],1)
      }

      if (block_type=="imh_proposal")
      {
        blocks[["order_of_mcmc"]] = c(blocks[["order_of_mcmc"]],2)
      }

      if (block_type=="m_proposal")
      {
        blocks[["order_of_mcmc"]] = c(blocks[["order_of_mcmc"]],3)
      }

      if (block_type=="unadjusted_proposal")
      {
        blocks[["order_of_mcmc"]] = c(blocks[["order_of_mcmc"]],4)
      }
    }
  }

  cpp_function_name = paste(block_name,factor_number,sep="")
  R_function_name = paste(cpp_function_name,'_R',sep="")

  #temp_filename = paste(cpp_function_name,".cpp",sep="")
  xptr_name = paste(cpp_function_name,"getXPtr",sep="_")

  # ignore block if block number is not positive
  if (factor_number>0)
  {
    if (is_custom==TRUE)
    {
      pt = parameter_types_for_cpp(block_code)
      which_proposed_parameters = pt[[1]]
      which_parameters = pt[[2]]
      which_proposal_parameters = pt[[3]]
      which_data = pt[[4]]

      actual_cpp_function_name = function_name_for_cpp(block_code)

      rt = return_types_for_cpp(block_name,line_counter,which_proposed_parameters,which_parameters,which_proposal_parameters,which_data)
      return_type = rt[[1]]
      args_for_typedef = rt[[2]]
      check_cpp_function_signature(block_code, args_for_typedef, block_name, line_counter, actual_cpp_function_name)
      R_args = rt[[3]]
      proposal_type = rt[[4]]

      writeLines(c(paste("SEXP ",xptr_name,"();",sep=""),
                   '\n',
                   block_code,
                   '\n',
                   "// [[Rcpp::export]]",
                   paste("SEXP ",xptr_name,"() {",sep=""),
                   getter_lines(return_type, args_for_typedef, actual_cpp_function_name),
                   "}",
                   '\n'),
                 fileConn)

      if (verify_cpp_function_types)
      {
        my_list = list(xptr_name,0,RcppXPtrUtils::cppXPtr(block_code,plugins=c("cpp11"),depends = paste(c("ilike","RcppArmadillo","BH"),external_packages) ))
        names(my_list) = c(xptr_name,block_name,paste("verify_",xptr_name,sep=""))
      }
      else
      {
        my_list = list(xptr_name,0)
        names(my_list) = c(xptr_name,block_name)
      }

      if (length((blocks[[block_type]]))==0)
      {
        blocks[[block_type]][[factor_number]] = my_list
      }
      else if (factor_number!=length((blocks[[block_type]])))
      {
        blocks[[block_type]][[factor_number]] = my_list
      }
      else
      {
        blocks[[block_type]][[factor_number]] = append(blocks[[block_type]][[factor_number]],my_list)
      }

      if (proposal_type!=0)
      {
        blocks[[block_type]][[factor_number]][["type"]] = proposal_type
      }

    }
    else
    {
      # Either an ilike function, ilike::name(arguments), or an R expression
      # (a call, a string, a number, an if/else, optionally assigned with
      # name=expression). Whitespace is only removed for ilike functions, so
      # that strings in R expressions are kept intact.
      if (block_name %in% c("adapt_m_proposal","adapt_mh_proposal"))
        stop(paste("Block ",block_name,", line number ",line_counter,": an adaptation function must be written in C++.",sep=""))
      block_function <- trimws(block_function)
      compact_block_function <- gsub("\\s+", "", block_function)

      if (grepl("^[^(]*=\\s*ilike::", compact_block_function) && find_top_level_assignment(compact_block_function) > 0)
      {
        stop("When specifying an ilike function, you should not have an output (e.g. don't use x=ilike::mvnorm(...)).")
      }

      # Split input into function name and arguments
      parts <- strsplit(compact_block_function, "\\(")[[1]]
      if ( (length(parts)>1) && grepl("^ilike::", compact_block_function) )
      {
        block_function <- compact_block_function
        function_name <- parts[1]
        if ( (substr(block_function,nchar(function_name)+1,nchar(function_name)+1)!="(") || (substr(block_function,nchar(block_function),nchar(block_function))!=")"))
        {
          stop(paste("Block ",block_name,", line number ",line_counter,": input does not specify a function.",sep=""))
        }
        arg_string <- substr(block_function,nchar(function_name)+2,nchar(block_function)-1)

        ilike_split_name = strsplit(function_name,"::")[[1]]

        if ( (length(ilike_split_name)>1) && (ilike_split_name[1]=="ilike") )
        {
          is_like_function = TRUE
          ilike_type = paste(ilike_split_name[2:length(ilike_split_name)],collapse = "::")

          if (grepl("=", ilike_split_name[1]))
          {
            stop("When specifying an ilike function, you should not have an output (e.g. don't use x=ilike::mvnorm(...)).")
          }
        }
        else
        {
          is_like_function = FALSE
        }
      }
      else
      {
        # An R expression.
        is_like_function = FALSE
      }

      if (is_like_function==TRUE)
      {
        if ( (block_name=="prior") || (block_name=="is_proposal") || (block_name=="imh_proposal") || (block_name=="mh_proposal") || (block_name=="unadjusted_proposal") || (block_name=="m_proposal") || (block_name=="m_adaptor") || (block_name=="mh_adaptor") || (block_name=="smc_adaptor") || (block_name=="smc_sequence") || (block_name=="enk_sequence") || (block_name=="linear_gaussian_transition_model") || (block_name=="nonlinear_gaussian_transition_model") || (block_name=="linear_gaussian_data_model") || (block_name=="nonlinear_gaussian_data_model") )
        {
          split_arg_string = split_string_at_comma_ignoring_parentheses(arg_string)

          variables = split_arg_string[1]

          parameters = list()
          if (length(split_arg_string)>1)
          {
            for (k in 2:(length(split_arg_string)))
            {
              parameters[[k-1]] = split_arg_string[k]
            }
          }

          my_list = list(list(type=ilike_type,
                              variables=variables,
                              parameters=parameters))
          names(my_list) = c(block_name)

          if (length((blocks[[block_type]]))==0)
          {
            blocks[[block_type]][[factor_number]] = my_list
          }
          else if (factor_number!=length((blocks[[block_type]])))
          {
            blocks[[block_type]][[factor_number]] = my_list
          }
          else
          {
            blocks[[block_type]][[factor_number]] = append(blocks[[block_type]][[factor_number]],my_list)
          }

        }
        else if ( (block_name=="mcmc_termination") || (block_name=="adaptive_resampling") || (block_name=="adaptive_target") || (block_name=="smc_termination") || (block_name=="reinforce_gradient") || (block_name=="enk_likelihood_index") || (block_name=="enk_shifter") || (block_name=="ssm") || (block_name=="sbi_likelihood") )
        {
          split_arg_string = split_string_at_comma_ignoring_parentheses(arg_string)

          parameters = list()
          if (length(split_arg_string)>0)
          {
            for (k in 1:(length(split_arg_string)))
            {
              parameters[[k]] = split_arg_string[k]
            }
          }

          my_list = list(list(type=ilike_type,
                              parameters=parameters))
          names(my_list) = c(block_name)

          if (length((blocks[[block_type]]))==0)
          {
            blocks[[block_type]][[factor_number]] = my_list
          }
          else if (factor_number!=length((blocks[[block_type]])))
          {
            blocks[[block_type]][[factor_number]] = my_list
          }
          else
          {
            blocks[[block_type]][[factor_number]] = append(blocks[[block_type]][[factor_number]],my_list)
          }

        }
        else if (block_name=="algorithmic_likelihood")
        {
          split_arg_string = split_string_at_comma_ignoring_parentheses(arg_string)

          # the inner model file: the argument named model, or else the first
          # (the other arguments are checked by the C++ registry, which reads
          # the file name as its argument "model")
          model_position = 1
          for (k in seq_along(split_arg_string))
          {
            if (split_keyword_argument(split_arg_string[k])[[1]]=="model")
            {
              model_position = k
              break
            }
          }
          sub_filename = split_keyword_argument(split_arg_string[model_position])[[2]]

          parameters = as.list(split_arg_string[-model_position])

          sub_nesting_level = nesting_level + 1

          sub_filename = gsub('"', '', sub_filename)
          sub_filename = gsub("'", '', sub_filename)
          model_file = sub_filename
          sub_filename = resolve_included_file(sub_filename, source_directories, block_name, line_counter)
          my_list = list(list(type=ilike_type,
                              model_file=model_file,
                              model=if (!is.null(.ilike_env$recorded_blocks)) NULL else ilike::compile(filename=sub_filename,constants=constants,external_packages=external_packages,julia_bin_dir=julia_bin_dir,julia_required_libraries=julia_required_libraries,verify_cpp_function_types=verify_cpp_function_types,keep_temporary_recipe_code=keep_temporary_recipe_code,nesting_level=sub_nesting_level,print_block_ends=print_block_ends),
                              parameters=parameters))
          names(my_list) = c(block_name)

          if (length((blocks[[block_type]]))==0)
          {
            blocks[[block_type]][[factor_number]] = my_list
          }
          else if (factor_number!=length((blocks[[block_type]])))
          {
            blocks[[block_type]][[factor_number]] = my_list
          }
          else
          {
            blocks[[block_type]][[factor_number]] = append(blocks[[block_type]][[factor_number]],my_list)
          }
        }
        else
        {
          stop(paste("Block ",block_name,", line number ",line_counter,": ",block_name," is invalid block type.",sep=""))
        }
      }
      else
      {

        # need to check if output is assigned from function (for simulate):
        # output_variable=expression, with "=" at the top level (not a named
        # argument such as log=TRUE, and not "==")
        assignment_position = find_top_level_assignment(block_function)
        if (assignment_position > 0)
        {
          output_variable = trimws(substr(block_function, 1, assignment_position-1))
          function_to_use = trimws(substr(block_function, assignment_position+1, nchar(block_function)))
          if ( (output_variable=="") || grepl("[[:space:](){}\\[\\],\"'`]", output_variable) )
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": the output name ",output_variable," before \"=\" is not a variable name.",sep=""))
          }
        }
        else
        {
          output_variable = ""
          function_to_use = block_function
        }

        function_to_use = convert_dollar(function_to_use)
        function_info = ilike_parse(function_to_use,
                                    constants)

        R_function_arguments = function_info[[2]]

        cpp_function_arguments_string = ""
        R_function_arguments_string = ""
        which_proposed_parameters = c()
        which_parameters = c()
        which_proposal_parameters = c()
        which_data = c()
        if (length(R_function_arguments)>0)
        {
          which_proposed_parameters = matrix(0,length(R_function_arguments))
          which_parameters = matrix(0,length(R_function_arguments))
          which_proposal_parameters = matrix(0,length(R_function_arguments))
          which_data = matrix(0,length(R_function_arguments))

          for (i in 1:length(R_function_arguments))
          {
            split_at_dot = strsplit(R_function_arguments[i],"\\.")[[1]]

            any_lists = FALSE

            if (split_at_dot[1]=="proposed_parameters")
            {
              which_proposed_parameters[i] = 1
              any_lists = TRUE
            }

            if (split_at_dot[1]=="parameters")
            {
              which_parameters[i] = 1
              any_lists = TRUE
            }

            if (split_at_dot[1]=="proposal_parameters")
            {
              which_proposal_parameters[i] = 1
              any_lists = TRUE
            }

            if (split_at_dot[1]=="data")
            {
              which_data[i] = 1
              any_lists = TRUE
            }

            if (length(split_at_dot)==0)
            {
              stop(paste("Block ",block_name,", line number ",line_counter,": argument is of size zero.",sep=""))
            }
            else if (length(split_at_dot)==1)
            {
              if (any_lists)
              {
                cpp_function_arguments_string = paste(cpp_function_arguments_string,',parameters_to_list(',split_at_dot[1],')',sep="")
              }
              else
              {
                cpp_function_arguments_string = paste(cpp_function_arguments_string,split_at_dot[1],sep=",")
              }
              R_function_arguments_string = paste(R_function_arguments_string,split_at_dot[1],sep=",")
            }
            else if (length(split_at_dot)>=2)
            {
              cpp_function_arguments_string = paste(cpp_function_arguments_string,',',split_at_dot[1],'["',paste(split_at_dot[2:length(split_at_dot)],collapse=""),'"]',sep="")
              R_function_arguments_string = paste(R_function_arguments_string,',',split_at_dot[1],'$',paste(split_at_dot[2:length(split_at_dot)],collapse=""),sep="")
            }
          }

          cpp_function_arguments_string = substr(cpp_function_arguments_string,2,nchar(cpp_function_arguments_string))
          R_function_arguments_string = substr(R_function_arguments_string,2,nchar(R_function_arguments_string))
        }

        # give C++ wrapper for this
        # write to cpp file
        # source
        # delete file

        proposal_type = 0

        # if (R_functions)
        # {
        #   R_function_arguments_string = ""
        #   for (r in 1:length(R_function_arguments))
        #   {
        #     paste(R_function_arguments_string,sep="")
        #   }
        # }

        if (block_name=="data")
        {
          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a data function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in a data function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in a data function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a data function.",sep=""))
          }

          return_type = "Data"
          arguments = c()
          #args_for_typedef = ""
          R_args = ""

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_prior")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a prior.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "double"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_gradient_log_prior")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const std::string &variable"
          arguments[2] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "variable,parameters"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_second_gradient_log_prior")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const std::string &variable1"
          arguments[2] = "const std::string &variable2"
          arguments[3] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"

          R_args = "variable1,variable2,parameters"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_likelihood")
        {
          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "double"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          arguments[2] = "const Data &data"
          #args_for_typedef = "const Parameters&"

          R_args = "parameters,data"

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_gradient_log_likelihood")
        {
          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const std::string &variable"
          arguments[2] = "const Parameters &parameters"
          arguments[3] = "const Data &data"
          #args_for_typedef = "const Parameters&"

          R_args = "variable,parameters,data"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_second_gradient_log_likelihood")
        {
          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const std::string &variable1"
          arguments[2] = "const std::string &variable2"
          arguments[3] = "const Parameters &parameters"
          arguments[4] = "const Data &data"
          #args_for_typedef = "const Parameters&"

          R_args = "variable1,variable2,parameters,data"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_prior")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a prior.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "RandomNumberGenerator &rng"
          #args_for_typedef = "RandomNumberGenerator&"

          R_args = ""

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_is_proposal")
        {

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0)  )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &proposal_parameters"
            arguments[3] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,proposal_parameters,data"
            proposal_type = 4
          }
          else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,data"
            proposal_type = 3
          }
          else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &proposal_parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,proposal_parameters"
            proposal_type = 2
          }
          else
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters"
            proposal_type = 1
          }

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_is_proposal")
        {
          # if (output_variable=="")
          # {
          #   stop(paste("Block ",block_name,", line number ",line_counter,": no output variables specified, need output_variable=some_function(...).",sep=""))
          # }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()

          if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
          {
            arguments = c()
            arguments[1] = "RandomNumberGenerator &rng"
            arguments[2] = "const Parameters &proposal_parameters"
            arguments[3] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposal_parameters,data"

            proposal_type = 4
          }
          else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
          {
            arguments = c()
            arguments[1] = "RandomNumberGenerator &rng"
            arguments[2] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "data"

            proposal_type = 3
          }
          else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
          {
            arguments = c()
            arguments[1] = "RandomNumberGenerator &rng"
            arguments[2] = "const Parameters &proposal_parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "proposal_parameters,data"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            arguments[1] = "RandomNumberGenerator &rng"
            #args_for_typedef = "const Parameters&"
            R_args = ""
            proposal_type = 1
          }

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_mh_proposal")
        {
          if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &parameters"
            arguments[3] = "const Parameters &proposal_parameters"
            arguments[4] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,parameters,proposal_parameters,data"

            proposal_type = 4
          }
          else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &parameters"
            arguments[3] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,parameters,data"
            proposal_type = 3
          }
          else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &parameters"
            arguments[3] = "const Parameters &proposal_parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,parameters,proposal_parameters"
            proposal_type = 2
          }
          else
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,parameters"
            proposal_type = 1
          }

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_mh_proposal")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()

          if (sum(which_parameters)>0)
          {
            if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Parameters &proposal_parameters"
              arguments[4] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,proposal_parameters,data"
              proposal_type = 4
            }
            else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,data"
              proposal_type = 3
            }
            else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Parameters &proposal_parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,proposal_parameters"
              proposal_type = 2
            }
            else
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters"
              proposal_type = 1
            }
          }
          else
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": no parameters used, should this have been specified as simulate_imh_proposal?",sep=""))
          }

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_unadjusted_proposal")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()

          if (sum(which_parameters)>0)
          {
            if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Parameters &proposal_parameters"
              arguments[4] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,proposal_parameters,data"
              proposal_type = 4
            }
            else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,data"
              proposal_type = 3
            }
            else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Parameters &proposal_parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,proposal_parameters"
              proposal_type = 2
            }
            else
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters"
              proposal_type = 1
            }
          }
          else
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": no parameters used, should this have been specified as simulate_imh_proposal?",sep=""))
          }

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_imh_proposal")
        {
          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &proposal_parameters"
            arguments[3] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,proposal_parameters,data"
            proposal_type = 4
          }
          else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Data &data"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,data"
            proposal_type = 3
          }
          else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            arguments[2] = "const Parameters &proposal_parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "proposed_parameters,proposal_parameters"
            proposal_type = 2
          }
          else
          {
            return_type = "double"
            arguments = c()
            arguments[1] = "const Parameters &proposed_parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "parameters"
            proposal_type = 1
          }

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_imh_proposal")
        {
          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()

          if (sum(which_parameters)==0)
          {
            if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &proposal_parameters"
              arguments[3] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "proposal_parameters,data"
              proposal_type = 4
            }
            else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "data"
              proposal_type = 3
            }
            else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &proposal_parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "proposal_parameters"
              proposal_type = 2
            }
            else
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              #args_for_typedef = "const Parameters&"
              R_args = ""
              proposal_type = 1
            }
          }
          else
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": parameters used, should this have been specified as simulate_mh_proposal?",sep=""))
          }

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_m_proposal")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()

          if (sum(which_parameters)>0)
          {
            if ( (sum(which_data)>0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Parameters &proposal_parameters"
              arguments[4] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,proposal_parameters,data"
              proposal_type = 4
            }
            else if ( (sum(which_data)>0) && (sum(which_proposal_parameters)==0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Data &data"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,data"
              proposal_type = 3
            }
            else if ( (sum(which_data)==0) && (sum(which_proposal_parameters)>0) )
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              arguments[3] = "const Parameters &proposal_parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters,proposal_parameters"
              proposal_type = 2
            }
            else
            {
              arguments = c()
              arguments[1] = "RandomNumberGenerator &rng"
              arguments[2] = "const Parameters &parameters"
              #args_for_typedef = "const Parameters&"
              R_args = "parameters"
              proposal_type = 1
            }
          }
          else
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": no parameters used, invalid proposal type?",sep=""))
          }

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="mcmc_weights")
        {
          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a mcmc_weights function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a mcmc_weights function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "NumericVector"
          arguments = c()

          if (R_functions==TRUE)
          {
            function_body = paste('function() { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
          }
          else
          {
            function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); NumericVector output = NumericVector(f(',cpp_function_arguments_string,')); return output;',sep="")
          }

        }
        else if (block_name=="enk_likelihood_index")
        {
          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a enk_likelihood_index function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a enk_likelihood_index function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "NumericVector"
          arguments = c()

          if (R_functions==TRUE)
          {
            function_body = paste('function() { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
          }
          else
          {
            function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); NumericVector output = NumericVector(f(',cpp_function_arguments_string,')); return output;',sep="")
          }

        }
        else if (block_name %in% c("m_factor_index","mh_factor_index","imh_factor_index","unadjusted_factor_index","m_cut_factor_index","mh_cut_factor_index","imh_cut_factor_index","unadjusted_cut_factor_index"))
        {
          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in a factor_index function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a factor_index function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "NumericVector"
          arguments = c()

          if (R_functions==TRUE)
          {
            function_body = paste('function() { return(',R_function_name,'(',R_function_arguments_string,')) }',sep="")
          }
          else
          {
            function_body = paste('Function f(Environment::global_env()["',R_function_name,'"]); NumericVector output = NumericVector(f(',cpp_function_arguments_string,')); return output;',sep="")
          }

        }
        else if (block_name=="simulate_data_model")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in a data_model.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Data"
          arguments = c()
          arguments[1] = "RandomNumberGenerator &rng"
          arguments[2] = "const Parameters &parameters"
          #args_for_typedef = "RandomNumberGenerator&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="summary_statistics")
        {
          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Data"
          arguments = c()
          arguments[1] = "const Data &data"
          #args_for_typedef = "const Parameters&"
          R_args = "data"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="nonlinear_gaussian_data_function")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Data"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_transition_model")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "RandomNumberGenerator &rng"
          arguments[2] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="nonlinear_gaussian_transition_function")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="simulate_transition_proposal")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "RandomNumberGenerator &rng"
          arguments[2] = "const Parameters &parameters"
          arguments[3] = "const Data &data"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters,data"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="enk_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="enk_inverse_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="linear_gaussian_data_matrix")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            arguments = c()
            arguments[1] = "const Parameters &parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "parameters"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            R_args = ""
            proposal_type = 1
          }

          return_type = "arma::mat"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="linear_gaussian_data_covariance")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            arguments = c()
            arguments[1] = "const Parameters &parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "parameters"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            R_args = ""
            proposal_type = 1
          }

          return_type = "arma::mat"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if ( (block_name=="linear_gaussian_data_variable") || (block_name=="linear_gaussian_data_state_variable") )
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          arguments = c()
          R_args = ""

          return_type = "std::string"

          function_body = get_string_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="data_variable")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          arguments = c()
          R_args = ""

          return_type = "std::string"

          function_body = get_string_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="nonlinear_gaussian_data_covariance")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          # Constant (type 1) or a function of the parameters (type 2), as for
          # the other covariance blocks.
          if (sum(which_parameters)>0)
          {
            arguments = c()
            arguments[1] = "const Parameters &parameters"
            R_args = "parameters"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            R_args = ""
            proposal_type = 1
          }

          return_type = "arma::mat"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="nonlinear_gaussian_data_variable")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          arguments = c()
          R_args = ""

          return_type = "std::string"

          function_body = get_string_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="linear_gaussian_transition_matrix")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            arguments = c()
            arguments[1] = "const Parameters &parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "parameters"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            R_args = ""
            proposal_type = 1
          }

          return_type = "arma::mat"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="linear_gaussian_transition_covariance")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            arguments = c()
            arguments[1] = "const Parameters &parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "parameters"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            R_args = ""
            proposal_type = 1
          }

          return_type = "arma::mat"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="linear_gaussian_transition_variable")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          arguments = c()
          R_args = ""

          return_type = "std::string"

          function_body = get_string_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="nonlinear_gaussian_transition_covariance")
        {

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            arguments = c()
            arguments[1] = "const Parameters &parameters"
            #args_for_typedef = "const Parameters&"
            R_args = "parameters"
            proposal_type = 2
          }
          else
          {
            arguments = c()
            R_args = ""
            proposal_type = 1
          }

          return_type = "arma::mat"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="nonlinear_gaussian_transition_variable")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from parameters not possible in this function.",sep=""))
          }

          arguments = c()
          R_args = ""

          return_type = "std::string"

          function_body = get_string_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="evaluate_log_transition_model")
        {

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          return_type = "double"
          arguments = c()
          arguments[1] = "const Parameters &proposed_parameters"
          arguments[2] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "proposed_parameters,parameters"

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_potential_function")
        {

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "double"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          arguments[2] = "const Data &data"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters,data"

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="evaluate_log_transition_proposal")
        {

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "double"
          arguments = c()
          arguments[1] = "const Parameters &proposed_parameters"
          arguments[2] = "const Parameters &parameters"
          arguments[3] = "const Data &data"
          #args_for_typedef = "const Parameters&"
          R_args = "proposed_parameters,parameters,data"

          function_body = get_double_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)
        }
        else if (block_name=="m_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="m_inverse_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="m_transform_jacobian_matrix")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="mh_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="mh_inverse_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="mh_transform_jacobian_matrix")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="unadjusted_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="unadjusted_inverse_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="unadjusted_transform_jacobian_matrix")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="imh_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="imh_inverse_transform")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "Parameters"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_parameters_output_function_body(output_variable,R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else if (block_name=="imh_transform_jacobian_matrix")
        {
          if (sum(which_data)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from data not possible in this function.",sep=""))
          }

          if (sum(which_proposed_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposed parameters not possible in this function.",sep=""))
          }

          if (sum(which_proposal_parameters)>0)
          {
            stop(paste("Block ",block_name,", line number ",line_counter,": using variables from proposal parameters not possible in this function.",sep=""))
          }

          return_type = "arma::mat"
          arguments = c()
          arguments[1] = "const Parameters &parameters"
          #args_for_typedef = "const Parameters&"
          R_args = "parameters"

          function_body = get_matrix_output_function_body(R_functions,R_args,R_function_name,R_function_arguments_string,cpp_function_arguments_string)

        }
        else
        {
          stop(paste('Block ',block_name,', line number ',line_counter,': block is of unknown type. Did you specify an ilike function? If so, include "ilike::" before the function name.',sep=""))
        }

        if (R_functions)
        {
          eval(parse(text=paste(R_function_name,function_info[[1]],sep="")))
          my_list = list(eval(parse(text=function_body)))
          names(my_list) = c(block_name)
        }
        else
        {
          args_for_typedef = paste(arguments,collapse=",")

          code = paste(return_type,' ',cpp_function_name,'(',sep="")
          if (length(arguments)>0)
          {
            for (i in 1:length(arguments))
            {
              code = paste(code,arguments[i],sep="")
              if (i!=length(arguments))
              {
                code = paste(code,',',sep="")
              }
            }
          }
          code = paste(code,') {',function_body,' }',sep="")

          writeLines(c('/*** R',
                       paste(R_function_name,function_info[[1]],sep=""),
            '*/',
            '\n',
            'using namespace Rcpp;',
            '#include <ilike.h>',
            '\n',
            paste("SEXP ",xptr_name,"();",sep=""),
            '\n',
            code,
            '\n',
            "// [[Rcpp::export]]",
            paste("SEXP ",xptr_name,"() {",sep=""),
            getter_lines(return_type, args_for_typedef, cpp_function_name),
            "}",
            '\n'),
            fileConn)

          # writeLines(c(
          #   '/*** R',
          #   paste(R_function_name,function_info[[1]],sep=""),
          #   '*/'), fileConn)

          #my_list = list(get(xptr_name)())
          my_list = list(xptr_name,0)
          names(my_list) = c(xptr_name,block_name)
        }
        #my_list = list(RcppXPtrUtils::cppXPtr(code,plugins=c("cpp11"),depends = c("ilike","RcppArmadillo","BH","dqrng","sitmo")))

        if (length((blocks[[block_type]]))==0)
        {
          blocks[[block_type]][[factor_number]] = my_list
        }
        else if (factor_number!=length((blocks[[block_type]])))
        {
          blocks[[block_type]][[factor_number]] = my_list
        }
        else
        {
          blocks[[block_type]][[factor_number]] = append(blocks[[block_type]][[factor_number]],my_list)
        }

        if (proposal_type!=0)
        {
          if ("type" %in% names(blocks[[block_type]][[factor_number]]))
          {
            if (blocks[[block_type]][[factor_number]][["type"]]!=proposal_type)
              stop(paste("Block ",block_name,", line number ",line_counter,": different parts of the proposal/transition model/measurement model are of different types (maybe one relies on additional parameters and/or data, and the other does not?)",sep=""))
          }
          # Stored in the block (as for C++ functions); it was set on my_list
          # after my_list had been stored, so it never reached the model.
          blocks[[block_type]][[factor_number]][["type"]] = proposal_type
        }

      }

    }
  }

  return(blocks)
}


check_types = function(blocks)
{
  if ("data" %in% names(blocks))
  {
    for (i in 1:length(blocks[["data"]]))
    {
      current_factor = blocks[["data"]][[i]]
      if ("data" %in% names(current_factor))
      {
        which_index = which(names(current_factor) == "data")
        for (j in 1:length(which_index))
        {
          if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
            RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Data")
        }
      }
    }
  }

  for (i in 1:length(blocks[["factor"]]))
  {
    current_factor = blocks[["factor"]][[i]]

    if ("evaluate_log_prior" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_prior")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "double", c("const Parameters&"))
      }
      }
    }

    if ("simulate_prior" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_prior")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&"))
      }
      }
    }

    if ("evaluate_log_likelihood" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_likelihood")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Data&"))
      }
      }
    }

    if ("simulate_data_model" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_data_model")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "Data", c("RandomNumberGenerator&","const Parameters&"))
      }
      }
    }

    if ("summary_statistics" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "summary_statistics")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "Data", c("const Data&"))
      }
      }
    }

    if ("nonlinear_gaussian_data_function" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "nonlinear_gaussian_data_function")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "Data", c("const Parameters&"))
      }
      }
    }

    if ("linear_gaussian_data_matrix" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_data_matrix")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c()) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c("const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid linear_gaussian_data_matrix specified.")
        }

        if ("type" %in% names(blocks[["factor"]][[i]]))
        {
          if (blocks[["factor"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("linear_gaussian_data_matrix and linear_gaussian_data_covariance functions are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both linear_gaussian_data_matrix and linear_gaussian_data_covariance.")
        }
        #blocks[["linear_gaussian_data_matrix"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("linear_gaussian_data_covariance" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_data_covariance")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c()) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c("const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid linear_gaussian_data_covariance specified.")
        }

        if ("type" %in% names(blocks[["factor"]][[i]]))
        {
          if (blocks[["factor"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("linear_gaussian_data_matrix and linear_gaussian_data_covariance functions are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both linear_gaussian_data_matrix and linear_gaussian_data_covariance.")
        }

        #blocks[["linear_gaussian_data_covariance"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("linear_gaussian_data_variable" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_data_variable")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "std::string", c(""))
      }
      }
    }

    if ("linear_gaussian_data_state_variable" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_data_variable")
      for (j in 1:length(which_index))
      {
        if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
        {
          RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "std::string", c(""))
        }
      }
    }

    if ("nonlinear_gaussian_data_covariance" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "nonlinear_gaussian_data_covariance")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c()) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c("const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid nonlinear_gaussian_data_covariance specified.")
        }

        #blocks[["nonlinear_gaussian_data_covariance"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("nonlinear_gaussian_data_variable" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "nonlinear_gaussian_data_variable")
      for (j in 1:length(which_index))
      {
        if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
        {
          RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "std::string", c(""))
        }
      }
    }

    if ("data_variable" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "data_variable")
      for (j in 1:length(which_index))
      {
        if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
        {
          RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "std::string", c(""))
        }
      }
    }

  }

  for (i in 1:length(blocks[["is_proposal"]]))
  {
    current_factor = blocks[["is_proposal"]][[i]]

    if ("evaluate_log_is_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_is_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid importance proposal specified.")
        }

        #blocks[["is_proposal"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("simulate_is_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_is_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid importance proposal specified.")
        }

        if ("type" %in% names(blocks[["is_proposal"]][[i]]))
        {
          if (blocks[["is_proposal"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("evaluate_log_is_proposal and simulate_is_proposal are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both evaluate_log_is_proposal and simulate_is_proposal.")
        }
      }
      }
    }
  }

  for (i in 1:length(blocks[["mh_proposal"]]))
  {
    current_factor = blocks[["mh_proposal"]][[i]]

    if ("evaluate_log_mh_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_mh_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid mh proposal specified.")
        }

        blocks[["mh_proposal"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("simulate_mh_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_mh_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid mh proposal specified.")
        }

        if ("type" %in% names(blocks[["mh_proposal"]][[i]]))
        {
          if (blocks[["mh_proposal"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("evaluate_log_mh_proposal and simulate_mh_proposal are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both evaluate_log_mh_proposal and simulate_mh_proposal.")
        }
      }
      }
    }

  }

  for (i in 1:length(blocks[["unadjusted_proposal"]]))
  {
    current_factor = blocks[["unadjusted_proposal"]][[i]]

    if ("simulate_unadjusted_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_unadjusted_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid unadjusted proposal specified.")
        }

      }
      }
    }

  }

  for (i in 1:length(blocks[["imh_proposal"]]))
  {
    current_factor = blocks[["imh_proposal"]][[i]]

    if ("evaluate_log_imh_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_imh_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid imh proposal specified.")
        }

        blocks[["imh_proposal"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("simulate_imh_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_imh_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid independent mh proposal specified.")
        }

        if ("type" %in% names(blocks[["imh_proposal"]][[i]]))
        {
          if (blocks[["imh_proposal"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("evaluate_log_imh_proposal and simulate_imh_proposal are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both evaluate_log_imh_proposal and simulate_imh_proposal.")
        }
      }
      }
    }

  }

  for (i in 1:length(blocks[["m_proposal"]]))
  {
    current_factor = blocks[["m_proposal"]][[i]]

    if ("simulate_m_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_m_proposal")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE,TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&")) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[3] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Parameters&","const Data&")) }
                  , error = function(e) {proposal_type[4] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid m proposal specified.")
        }

        blocks[["m_proposal"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

  }

  for (i in 1:length(blocks[["transition_model"]]))
  {
    current_factor = blocks[["transition_model"]][[i]]

    if ("linear_gaussian_transition_matrix" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_transition_matrix")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c()) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c("const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid linear_gaussian_transition_matrix specified.")
        }

        if ("type" %in% names(blocks[["transition_model"]][[i]]))
        {
          if (blocks[["transition_model"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("linear_gaussian_transition_matrix and linear_gaussian_transition_covariance functions are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both linear_gaussian_transition_matrix and linear_gaussian_transition_covariance.")
        }

        #blocks[["linear_gaussian_transition_matrix"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("linear_gaussian_transition_covariance" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_transition_covariance")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        proposal_type = c(TRUE,TRUE)

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c()) }
                  , error = function(e) {proposal_type[1] <<- FALSE})

        tryCatch( { RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c("const Parameters&")) }
                  , error = function(e) {proposal_type[2] <<- FALSE})

        if (length(which(proposal_type==TRUE))==0)
        {
          stop("No valid linear_gaussian_transition_covariance specified.")
        }

        if ("type" %in% names(blocks[["transition_model"]][[i]]))
        {
          if (blocks[["transition_model"]][[i]][["type"]]!=which(proposal_type)[1])
          {
            stop("linear_gaussian_transition_matrix and linear_gaussian_transition_covariance functions are incompatible.")
          }
        }
        else
        {
          stop("Need to specify both linear_gaussian_transition_matrix and linear_gaussian_transition_covariance.")
        }

        #blocks[["linear_gaussian_transition_covariance"]][[i]][["type"]] = which(proposal_type)[1]
      }
      }
    }

    if ("linear_gaussian_transition_variable" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "linear_gaussian_transition_variable")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "std::string", c(""))
      }
      }
    }

    if ("nonlinear_gaussian_transition_covariance" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "nonlinear_gaussian_transition_covariance")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "arma::mat", c("const Parameters&"))
      }
      }
    }

    if ("nonlinear_gaussian_transition_variable" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "nonlinear_gaussian_transition_variable")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "std::string", c(""))
      }
      }
    }

  }

  for (i in 1:length(blocks[["transition_proposal"]]))
  {
    current_factor = blocks[["transition_proposal"]][[i]]

    if ("evaluate_log_transition_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_transition_proposal")
      for (j in 1:length(which_index))
      {
        if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
        {
          RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Data&"))
        }
      }
    }

    if ("simulate_transition_proposal" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "simulate_transition_proposal")
      for (j in 1:length(which_index))
      {
        if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
        {
          RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "Parameters", c("RandomNumberGenerator&","const Parameters&","const Data&"))
        }
      }
    }

  }

  for (i in 1:length(blocks[["enk_transform"]]))
  {
    current_factor = blocks[["enk_transform"]][[i]]

    if ("enk_transform" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "enk_transform")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "Parameters", c("const Parameters&"))
      }
      }
    }

    if ("enk_inverse_transform" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "enk_inverse_transform")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "Parameters", c("const Parameters&"))
      }
      }
    }

  }

  for (i in 1:length(blocks[["potential_function"]]))
  {
    current_factor = blocks[["potential_function"]][[i]]

    if ("evaluate_log_potential_function" %in% names(current_factor))
    {
      which_index = which(names(current_factor) == "evaluate_log_potential_function")
      for (j in 1:length(which_index))
      {
      if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
      {
        RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]],  "double", c("const Parameters&","const Parameters&","const Data&"))
      }
      }
    }

  }

  if ("method" %in% names(blocks))
  {
    for (i in 1:length(blocks[["method"]]))
    {
      current_factor = blocks[["method"]][[i]]

      if ("mcmc_weights" %in% names(blocks[["method"]][[i]]))
      {
        which_index = which(names(current_factor) == "mcmc_weights")
        for (j in 1:length(which_index))
        {
        if (inherits(current_factor[[paste("verify_",current_factor[[1]],sep="")]],"XPtr"))
        {
          RcppXPtrUtils::checkXPtr(current_factor[[which_index[j]+1]], "NumericVector")
        }
        }
      }
    }
  }

  return(blocks)
}

strip_out_xptr_stuff <- function(blocks)
{
  if (length(blocks)>0)
  {
    for (i in 1:length(blocks))
    {
      if (length(blocks[[i]])>0)
      {
        for (j in 1:length(blocks[[i]]))
        {
          which_xptr = c()
          current_names = names(blocks[[i]][[j]])
          for (k in 1:length(current_names))
          {
            if (!is.null(current_names))
            {
              if ( grepl("XPtr", current_names[k]) )
              {
                which_xptr = c(which_xptr,k)
              }
            }
          }
          if (length(which_xptr)>0)
          {
            blocks[[i]][[j]] = blocks[[i]][[j]][-which_xptr]
          }
        }
      }
    }
  }

  return(blocks)
}

# Record-only mode of the parser, for convert_ilike_file(): one entry per block
record_block <- function(block_type, block_name, number, line, code, block_function, is_custom)
{
  .ilike_env$recorded_blocks[[length(.ilike_env$recorded_blocks) + 1]] =
    list(type = block_type, name = block_name, number = number, line = line, code = code,
         block_function = block_function, custom = is_custom)
}

# Compile the generated C++ file of a recipe (the user's functions and the
# getters of their pointers) with Rcpp::sourceCpp, through the persistent
# cache; filenames: the recipe's files (their folders are on the include path).
# Used by compile() for both the old format and the ilike language.
source_generated_cpp <- function(model_for_compilation_name, filenames)
{
    # Strip ALL // [[Rcpp::depends(...)]] annotations so sourceCpp never calls
    # find.package() or Rcpp:::.validatePackages() for any of them — both of
    # which fail when LinkingTo-only packages are not on .libPaths() (R CMD
    # check test phase).  Resolve every include path directly via the
    # filesystem, without relying on find.package().
    find_pkg_include = function(pkg) {
      # system.file handles devtools-loaded packages (inst/include) and
      # normally-installed packages (include) correctly.
      inc = system.file("include", package = pkg)
      if (nchar(inc) > 0 && dir.exists(inc)) return(inc)
      # Rcpp is in Imports so find.package("Rcpp") always succeeds.  Its
      # parent directory is the lib that contains ALL sibling packages
      # (RcppArmadillo, BH, …), even when R CMD check has stripped .libPaths()
      # back to just the check lib and .Library.
      rcpp_lib = tryCatch(dirname(find.package("Rcpp")), error = function(e) "")
      search_libs = unique(Filter(function(x) !is.na(x) && nchar(x) > 0, c(
        .ilike_env$libname,
        rcpp_lib,
        .libPaths(),
        .Library,
        .Library.site,
        strsplit(Sys.getenv("R_LIBS",      ""), .Platform$path.sep)[[1]],
        strsplit(Sys.getenv("R_LIBS_USER", ""), .Platform$path.sep)[[1]],
        strsplit(Sys.getenv("R_LIBS_SITE", ""), .Platform$path.sep)[[1]]
      )))
      for (lib in search_libs) {
        candidate = file.path(lib, pkg, "include")
        if (dir.exists(candidate)) return(candidate)
      }
      return("")
    }

    # (and those that a user's own C++ names, in // [[Rcpp::depends(name)]])
    src_lines = readLines(model_for_compilation_name)
    named = regmatches(src_lines, regexec("^\\s*// *\\[\\[Rcpp::depends\\(([^)]*)\\)\\]\\]", src_lines))
    named = trimws(unlist(strsplit(vapply(named, function(m) if (length(m) == 2) m[2] else "", ""), ",", fixed = TRUE)))
    own_pkgs = c("ilike", "Rcpp", "RcppArmadillo", "BH")
    depends_pkgs = union(own_pkgs, named[nzchar(named)])
    include_flags = character(0)
    lib_flags = character(0)
    for (pkg in depends_pkgs)
    {
      inc = find_pkg_include(pkg)
      if (nchar(inc) > 0)
        include_flags = c(include_flags, paste0("-I", inc))
      else if (!(pkg %in% own_pkgs))
        stop("The model's C++ needs the package ", pkg, " (// [[Rcpp::depends(", pkg, ")]]), which is not installed.", call. = FALSE)
      if (pkg == "ilike")
      {
        # (ilike symbols are made globally visible at package load time in zzz.R
        # so that user DLLs compiled by sourceCpp share the same vtables.)
      }
      if (pkg == "RcppArmadillo")
      {
        ld = tryCatch(
          getExportedValue("RcppArmadillo", "RcppArmadilloLdFlags")(),
          error = function(e) {
            # getExportedValue failed (namespace not on .libPaths()).
            # On Windows, LAPACK/BLAS must be linked explicitly.
            # Search for Rlapack.dll in the most likely locations.
            if (.Platform$OS.type == "windows") {
              rlapack_dir = ""
              r_arch = .Platform$r_arch
              for (candidate in unique(Filter(nchar, c(
                if (nchar(r_arch) > 0) file.path(R.home("bin"), r_arch) else NULL,
                file.path(R.home("bin"), "x64"),
                R.home("bin")
              )))) {
                if (dir.exists(candidate) &&
                    file.exists(file.path(candidate, "Rlapack.dll"))) {
                  rlapack_dir = normalizePath(candidate, winslash = "/")
                  break
                }
              }
              if (nchar(rlapack_dir) > 0)
                paste0("-L", shQuote(rlapack_dir), " -lRlapack -lRblas")
              else
                ""
            } else ""
          }
        )
        if (nchar(ld) > 0)
          lib_flags = c(lib_flags, ld)
      }
    }

    # Strip Rcpp::depends annotations for LinkingTo-only packages (RcppArmadillo,
    # BH, ...) that are not on .libPaths() during R CMD check tests.
    # KEEP ilike itself so sourceCpp links against the main package DLL — this
    # is required on Linux/Windows where symbols are not resolved via flat namespace.
    src_lines = src_lines[!grepl("^// *\\[\\[Rcpp::depends\\((?!ilike)", src_lines, perl = TRUE)]
    writeLines(src_lines, model_for_compilation_name)

    # Persistent compile cache: derive a stable file path from the content
    # hash so that sourceCpp finds the same source/DLL across R sessions and
    # skips recompilation when the generated code hasn't changed.
    # The key includes a hash of the installed headers (inst/include), the
    # only ilike code a model is compiled against, so that a change to them
    # cannot reuse a stale model DLL. It does not include the package version
    # (owner, 2026-12-12): the version now changes with every code update, and
    # keying on it recompiled every model after each one, which was most of
    # CI's time, though nothing a model depends on had changed.
    cache_dir  <- tools::R_user_dir("ilike", "cache")
    header_files <- sort(list.files(system.file("include", package = "ilike"), full.names = TRUE))
    header_list  <- tempfile()
    # (and the flags of model_compile_flags(), where there are any: a model built
    # without them must not be used again)
    writeLines(c(unname(tools::md5sum(header_files)), if (Sys.info()[["sysname"]] == "Linux") "-fno-gnu-unique"), header_list)
    header_hash  <- substr(tools::md5sum(header_list)[[1]], 1, 8)
    unlink(header_list)
    ver_dir    <- file.path(cache_dir, paste0("h-", header_hash))
    dir.create(ver_dir, recursive = TRUE, showWarnings = FALSE)
    content_hash <- tools::md5sum(model_for_compilation_name)[[1]]
    cache_file   <- file.path(ver_dir, paste0("model_", content_hash, ".cpp"))
    # Safe when several R processes compile at once (test files run in
    # parallel, 2026-12-13). The source is written under a private name and
    # renamed into place, so no process reads a half-copied file; if another
    # process got there first, its copy has the same content.
    if (!file.exists(cache_file))
    {
      partial = tempfile("model_", tmpdir = ver_dir, fileext = ".part")
      file.copy(model_for_compilation_name, partial)
      if (!file.exists(cache_file))
        file.rename(partial, cache_file)
      unlink(partial)
    }
    # Each model gets its own Rcpp cache directory. Rcpp keeps an index
    # (cache.rds) and a counter (token.rds) in its cache directory and rewrites
    # them on every build, so a directory shared by all models let one process
    # read another's half-written index. A lock per model makes a second
    # process wait for the first to build it, then load the same DLL.
    build_dir = file.path(ver_dir, "build", substr(content_hash, 1, 16))
    dir.create(build_dir, recursive = TRUE, showWarnings = FALSE)
    lock = file.path(ver_dir, paste0("lock_", content_hash))
    acquire_compile_lock(lock)
    on.exit(unlink(lock, recursive = TRUE), add = TRUE)

    old_cppflags = Sys.getenv("PKG_CPPFLAGS")
    old_libs     = Sys.getenv("PKG_LIBS")
    # Add the directory of each input .ilike file to the include path so that
    # user headers (e.g. LV_step.h) sitting next to the .ilike file are found
    # when sourceCpp compiles from the cache directory.
    ilike_dirs = unique(normalizePath(dirname(filenames), mustWork = FALSE))
    ilike_dir_flags = paste0("-I", shQuote(ilike_dirs))
    new_cppflags = paste(c(include_flags, ilike_dir_flags, model_compile_flags()), collapse = " ")
    if (nchar(old_cppflags) > 0) new_cppflags = paste(new_cppflags, old_cppflags)
    new_libs = paste(lib_flags, collapse = " ")
    if (nchar(old_libs) > 0) new_libs = paste(new_libs, old_libs)
    Sys.setenv(PKG_CPPFLAGS = new_cppflags, PKG_LIBS = new_libs)
    on.exit({
      Sys.setenv(PKG_CPPFLAGS = old_cppflags)
      Sys.setenv(PKG_LIBS = old_libs)
    }, add = TRUE)

    # echo = FALSE: do not print the generated R functions (from R-expression
    # blocks) as they are defined. cacheDir: sourceCpp keeps its build (the
    # DLL) there; its default is the session's tempdir(), so without this every
    # new R session recompiled the model despite the stable source path.
    # A failure to load the built DLL is marked (ilike_load_error), so that
    # compile() does not ask for a version line: no version explains it.
    tryCatch(Rcpp::sourceCpp(cache_file, echo = FALSE, cacheDir = build_dir),
             error = function(e) stop(as_ilike_load_error(e)))
}

# Extra flags for compiling a model. On Linux, g++ marks the static and
# thread_local variables of inline functions and templates as "unique", and the
# dynamic linker then gives every loaded library the same one, also libraries
# loaded separately, as R loads models. The generated code keeps values within
# an evaluation in such variables, under the same names in every model but laid
# out for that model's own variables, so a second model used the first one's
# storage and crashed (or could find values that the first had kept). With
# -fno-gnu-unique each model has its own, as on macOS and Windows. clang makes
# no such symbols and does not know the flag, so the compiler is asked once.
model_compile_flags = function(sysname = Sys.info()[["sysname"]], compiler = NULL)
{
  if (sysname != "Linux")
    return(character(0))
  if (is.null(compiler) && !is.null(.ilike_env$model_compile_flags))
    return(.ilike_env$model_compile_flags)
  cxx = if (is.null(compiler)) system2(file.path(R.home("bin"), "R"), c("CMD", "config", "CXX"), stdout = TRUE) else compiler
  takes = system(paste(paste(cxx, collapse = " "), "-fno-gnu-unique -fsyntax-only -x c++ /dev/null"), ignore.stdout = TRUE, ignore.stderr = TRUE) == 0
  flags = if (takes) "-fno-gnu-unique" else character(0)
  if (is.null(compiler))
    .ilike_env$model_compile_flags = flags
  flags
}

# A lock for compiling one model: a directory, since creating one is atomic on
# every platform (it fails if the directory exists). A process waits while
# another holds it. A lock older than `stale` seconds is taken to be left by a
# process that died, and removed.
acquire_compile_lock = function(lock, stale = 1800, wait = 0.25)
{
  repeat
  {
    if (dir.create(lock, showWarnings = FALSE))
      return(invisible(TRUE))
    age = as.numeric(difftime(Sys.time(), file.mtime(lock), units = "secs"))
    if (!is.na(age) && (age > stale))
      unlink(lock, recursive = TRUE)
    else
      Sys.sleep(wait)
  }
}

# An error from sourceCpp that comes from loading the DLL it built (rather than
# from building it) gets the class ilike_load_error; R's limit on loaded DLLs
# gets advice, since every model compiled in a session stays loaded.
as_ilike_load_error = function(e)
{
  message = conditionMessage(e)
  if (!grepl("unable to load shared object", message, fixed = TRUE))
    return(e)
  if (grepl("maximal number of DLLs reached", message, fixed = TRUE))
    message = paste0(message, "\n\nEvery model compiled in an R session stays loaded, and R limits the number of loaded DLLs ",
                     "(", Sys.getenv("R_MAX_NUM_DLLS", "614"), "). Start a new R session, or raise the limit by setting ",
                     "the environment variable R_MAX_NUM_DLLS (at most 1000) before R starts.")
  structure(class = c("ilike_load_error", "error", "condition"), list(message = message, call = NULL))
}

#' Parse .ilike file to give a compiled ilike "recipe".
#'
#' @param filenames The name (and path) of the .ilike files containing the recipe, stored in a vector if there is more than one. A file may name the version of ilike it was written for with the line \code{// ilike-version: a.b.c.d}; it is then converted to this version first (\code{\link{convert_ilike_version}}). A file without one is read as written for this version.
#' @param constants (optional) A named list of values for the constants of the file, and for what its C++ functions read as \code{parameters["name"]} or \code{proposal_parameters["name"]}; the constants of an imported file are a list under the import's name. They override the file's defaults.
#' @param R_functions (optional) If TRUE, returns R functions. If FALSE, returns C++ functions.
#' @param external_packages (optional) A vector of names of other R packages the functions rely on.
#' @param julia_bin_dir (optional) The directory containing the Julia bin file - only needed if Julia functions are used.
#' @param julia_required_libraries (optional) Vector of strings, each of which is a Julia package that will be installed and loaded.
#' @param verify_cpp_function_types (optional) If TRUE, check the types of the parameters of user-defined .cpp functions. If FALSE (default), types are not checked.
#' @param keep_temporary_recipe_code (optional) If FALSE (default), the .cpp file generated for compilation is deleted. If TRUE, this file is kept, in R's temporary folder (tempdir()), and a message gives its path.
#' @param nesting_level (optional) The level of nesting of the current call to compile. A user should always use the default of 1.
#' @param print_block_ends (optional) If TRUE, print the end of each block of code. If FALSE (default), do not print the end of each block of code.
#' @param model_parameter_list Replaced by \code{constants}: a call with it stops with a message.
#' @return A list containing the recipe.
#' @export
compile <- function(filenames,
                    constants = list(),
                    R_functions = FALSE,
                    external_packages = c(),
                    julia_bin_dir="",
                    julia_required_libraries=c(),
                    verify_cpp_function_types=FALSE,
                    keep_temporary_recipe_code=FALSE,
                    nesting_level=1,
                    print_block_ends=FALSE,
                    model_parameter_list)
{
  refuse_old_parameter_lists(names(match.call()))

  if (length(filenames)==0)
    stop("No filenames provided.")

  for (i in 1:length(filenames))
  {
    if (!file.exists(filenames[i]))
    {
      stop(paste("File",filenames[i],"does not exist."))
    }
  }

  # Versions of the files (R/version.R): each file is converted from the
  # package version it names ("// ilike-version: a.b.c.d") to this one before
  # it is read; an error while reading a file that names no version adds how
  # to name one, with a suggestion from the file's dates. Done once, at the
  # outermost call (not for the converter's recording pass, or for the calls
  # compile() makes itself).
  if (nesting_level == 1 && is.null(.ilike_env$recorded_blocks) && !isTRUE(.ilike_env$versions_prepared))
  {
    prepared = prepare_ilike_versions(filenames)
    .ilike_env$versions_prepared = TRUE
    on.exit({ .ilike_env$versions_prepared = FALSE; unlink(prepared$temporary) }, add = TRUE)
    return(tryCatch(compile(prepared$files, constants = constants, R_functions = R_functions,
                            external_packages = external_packages, julia_bin_dir = julia_bin_dir,
                            julia_required_libraries = julia_required_libraries,
                            verify_cpp_function_types = verify_cpp_function_types,
                            keep_temporary_recipe_code = keep_temporary_recipe_code,
                            nesting_level = nesting_level, print_block_ends = print_block_ends),
                    error = function(e) ilike_version_error(e, prepared)))
  }

  # Files in the ilike language (dev/ilike-language.md) are read by the C++
  # parser (I3b). Since 0.0.3.3 (owner, 2026-12-09) files in the old format
  # (with /***...***/ block lines) are refused, with how to convert them;
  # the old parser below is kept for convert_ilike_file(), which uses it to
  # read the old files' blocks, and for tests that compare the two formats
  # (options(ilike.old_format = "parse"), for developers only).
  texts = vapply(filenames, function(f) paste(readLines(f, warn = FALSE), collapse = "\n"), character(1))
  in_language = vapply(texts, is_ilike_language_text, logical(1))
  if (all(in_language))
    return(compile_ilike_language(filenames, unname(texts), keep_temporary_recipe_code = keep_temporary_recipe_code,
                                  given_values = constants, external_packages = external_packages,
                                  julia_bin_dir = julia_bin_dir, julia_required_libraries = julia_required_libraries))
  if (is.null(.ilike_env$recorded_blocks) && !identical(getOption("ilike.old_format"), "parse"))
  {
    old = filenames[!in_language]
    stop(structure(class = c("ilike_old_format_error", "error", "condition"), list(call = NULL, message = paste0(if (length(old) == 1) "The file " else "The files ", paste(old, collapse = ", "),
                if (length(old) == 1) " is" else " are",
                " in the old .ilike format (with /***...***/ blocks), which this version of ilike no longer reads. ",
                "Convert the recipe to the ilike language with convert_ilike_file(), e.g. convert_ilike_file(",
                if (length(filenames) == 1) paste0("\"", filenames, "\"") else paste0("c(", paste0("\"", filenames, "\"", collapse = ", "), ")"),
                ", \"recipe.ilike\"), and compile the new file."))))
  }
  if (any(in_language))
    stop(paste("The files ", paste(filenames[!in_language], collapse = ", "),
               " are in the old format and the others in the ilike language: convert the old ones first.", sep = ""))

  # Directories of the input files: files named inside them (e.g. the inner
  # model of an algorithmic_likelihood) are looked for here first.
  source_directories = unique(dirname(normalizePath(filenames)))

  # (not when only recording blocks for the converter, which copies and
  # imports these files instead)
  for (i in seq_along(if (is.null(.ilike_env$recorded_blocks)) filenames else character(0)))
  {
    filename = filenames[i]
    basename = tools::file_path_sans_ext(filename)

    # Check if there is a file with a .py extension.
    if (file.exists(paste(basename,".py",sep="")))
    {
      reticulate::source_python(paste(basename,".py",sep=""),envir=globalenv())
    }

    # Check if there is a file with a .jl extension.
    if (file.exists(paste(basename,".jl",sep="")))
    {
      if (julia_bin_dir!="")
      {
        JuliaCall::julia_setup(julia_bin_dir)
        #Sys.setenv(JULIA_BINDIR = julia_bin_dir)
        output = my_julia_source(paste(basename,".jl",sep=""),julia_required_libraries)
        list2env(output, .GlobalEnv)
      }
      else
      {
        stop("Julia binary directory needs to be specified to use Julia functions.")
      }
      #JuliaCall::julia_source(paste(basename,".jl",sep=""))

      # Split julia file into lots of little files, and call mystring <- read_file("my_rnorm(n).jl"); my_rnorm <- JuliaCall::julia_eval(mystring) on each one
    }

    # Check if there is a file with a .R extension.
    if (file.exists(paste(basename,".R",sep="")))
    {
      source(paste(basename,".R",sep=""))
    }
  }

  # Close any file left open when parsing stops with an error (the flags are
  # cleared wherever a connection is closed normally).
  the_file_open = FALSE; ilikefileConn_open = FALSE; fileConn_open = FALSE
  on.exit({
    if (the_file_open) close(the_file)
    if (ilikefileConn_open) close(ilikefileConn)
    if (fileConn_open) close(fileConn)
  }, add = TRUE)

  if (length(filenames)>1)
  {
    temporary_stacked_ilike_filename = file.path(tempdir(), paste("temporary_ilike_file",nesting_level,"_",ceiling(stats::runif(1, 0, 10^7)),".ilike",sep=""))
    if (keep_temporary_recipe_code==FALSE)
      on.exit(unlink(temporary_stacked_ilike_filename), add = TRUE)
    ilikefileConn<-file(temporary_stacked_ilike_filename,open="w"); ilikefileConn_open = TRUE


    # Make temporary concatenation of all files, dealing with header matter first
    for (i in 1:length(filenames))
    {
      filename = filenames[i]
      the_file = file(filename,open="r"); the_file_open = TRUE
      while (TRUE)
      {

        line = readLines(the_file, n = 1)

        if (length(line) == 0) {
          break
        }

        if (substr(line, 1, 4)=="/***")
        {
          if (substr(line, nchar(line) - 4 + 1, nchar(line))=="***/")
          {
            break
          }
        }

        writeLines(line, ilikefileConn)
      }

      writeLines("\n", ilikefileConn)
      close(the_file); the_file_open = FALSE
    }


    for (i in 1:length(filenames))
    {
      filename = filenames[i]
      the_file = file(filename,open="r"); the_file_open = TRUE
      in_header = TRUE
      while (TRUE)
      {

        line = readLines(the_file, n = 1)

        if (length(line) == 0) {
          break
        }

        if (in_header==TRUE)
        {
          if (substr(line, 1, 4)=="/***")
          {
            if (substr(line, nchar(line) - 4 + 1, nchar(line))=="***/")
            {
              in_header = FALSE
            }
          }
        }

        if (in_header==FALSE)
        {
          writeLines(line, ilikefileConn)
        }
      }

      writeLines("\n", ilikefileConn)
      close(the_file); the_file_open = FALSE
    }

    close(ilikefileConn); ilikefileConn_open = FALSE
  }

  # Setup .cpp to be written to.
  model_for_compilation_name = file.path(tempdir(), paste("model_for_compilation",nesting_level,"_",ceiling(stats::runif(1, 0, 10^7)),".cpp",sep=""))
  if (keep_temporary_recipe_code==FALSE)
    on.exit(unlink(model_for_compilation_name), add = TRUE)
  fileConn<-file(model_for_compilation_name,open="w"); fileConn_open = TRUE

  if (length(filenames)>1)
  {
    the_file = file(temporary_stacked_ilike_filename,open="r"); the_file_open = TRUE
  }
  else
  {
    the_file = file(filenames,open="r"); the_file_open = TRUE
  }

  in_block = FALSE
  blocks = list(order_of_mcmc=c())
  block_code = ""
  starting_block_flag = FALSE
  pre_blocks = TRUE
  is_custom = FALSE
  line_counter = 0
  add_to_block_code = TRUE
  function_names = c()
  in_factor = FALSE

  factor_number = 0
  transition_model_number = 0
  potential_function_number = 0
  is_proposal_number = 0
  mh_proposal_number = 0
  unadjusted_proposal_number = 0
  imh_proposal_number = 0
  m_proposal_number = 0
  enk_transform_number = 0
  transition_proposal_number = 0
  data_number = 0
  #reinforce_gradient_number = 0
  method_number = 0
  block_type = "none"
  block_name = "none"
  #header = ""

  while ( TRUE ) {
    line = readLines(the_file, n = 1)
    line_counter = line_counter + 1
    if ( length(line) == 0 ) {
      break
    }

    if (starting_block_flag==TRUE)
    {
      starting_block_flag = FALSE
    }

    if ( (nchar(line)>=3) && (substr(line, 1, 3)=="//#") )
    {
      blocks = extract_block(blocks,block_type,block_name,number_to_pass_to_extract_block,line_counter,block_code,block_function,is_custom,constants,R_functions,external_packages,julia_bin_dir,julia_required_libraries,fileConn,verify_cpp_function_types,nesting_level,keep_temporary_recipe_code,print_block_ends,source_directories)
      in_block = FALSE
      starting_block_flag = TRUE
      is_custom = FALSE
      block_code = ""
    }
    else if (nchar(line)>=8)
    {
      if (substr(line, 1, 4)=="/***")
      {

        if (substr(line, nchar(line) - 4 + 1, nchar(line))=="***/")
        {
          # Write initial lines to file.
          if (pre_blocks==TRUE)
          {
            writeLines(c('// [[Rcpp::depends(RcppArmadillo)]]',
              '// [[Rcpp::depends(ilike)]]',
              '// [[Rcpp::depends(BH)]]',
              '#include <RcppArmadillo.h>',
              '\n',
              'using namespace Rcpp;',
              '#include <ilike.h>',
              'using namespace ilike;',
              '\n'),
              fileConn)

            writeLines(block_code,fileConn)
            if (!is.null(.ilike_env$recorded_blocks))
              record_block("pre", "pre", 0, line_counter, block_code, "", TRUE)

            pre_blocks = FALSE
            block_code = ""
          }

          # legitimate new section
          starting_block_flag = TRUE

          if (in_block==FALSE) # first block, or previous block wrapped up using //#
          {
            in_block = TRUE
          }
          else # end current block
          {
            blocks = extract_block(blocks,block_type,block_name,number_to_pass_to_extract_block,line_counter,block_code,block_function,is_custom,constants,R_functions,external_packages,julia_bin_dir,julia_required_libraries,fileConn,verify_cpp_function_types,nesting_level,keep_temporary_recipe_code,print_block_ends,source_directories)
            is_custom = FALSE
            block_code = ""
          }

          unparsed_block_name = substr(line, 5, nchar(line)-4)

          if (nchar(trimws(unparsed_block_name))==0)
          {
            stop(paste("Invalid file: line ",line_counter,", new section of file needs a name: use /***name***/.",sep=""))
          }
          split_block_name = split_string_at_comma_ignoring_parentheses(unparsed_block_name)
          new_block_info = determine_block_type(split_block_name,blocks,line_counter,block_type,block_name,factor_number,transition_model_number,potential_function_number,is_proposal_number,mh_proposal_number,unadjusted_proposal_number,imh_proposal_number,m_proposal_number,enk_transform_number,transition_proposal_number,data_number,method_number,print_block_ends)

          # expect input for each block in one of the following forms:
          # (a) /***evaluate_log_prior***/, followed by a C++ function
          # (b) /***evaluate_log_prior***/, in the case of a model with multiple factors, where this is the nth factor
          # (c) /***prior,ilike::lnorm(tau,1,1)***/, to use a lognormal distribution with parameters 1 and 1
          # (d) /***prior,ilike::lnorm(tau,1,1)***/, to use a lognormal distribution with parameters 1 and 1, in the case of a model with multiple factors, where this is the nth factor
          # (e) /***evaluate_log_prior,dlnorm(tau,1,1,TRUE)***/, so that we extract the named argument from the parameters read into the function, and input the other arguments, in this order, in to dlnorm (dlnorm in this case is a base R function, but it could be a user defined one in an R, python or julia file)
          # (f) /***evaluate_log_prior,dlnorm(tau,1,1,TRUE)***/, is the same case as (e), except that we have a model with multiple factors and this is the nth factor
          # (g) /***evaluate_log_likelihood,n,dnorm(data.y,0,recip(sqrt(tau)),TRUE)***/
          # (h) /***simulate_prior,tau=rlnorm(1,1,1)***/, when we simulate a variable
          # (i) /***simulate_prior,theta=rlnorm(1,1,1)***/, for simulations that involve multiple steps
          # (j) /***simulate_prior,tau=rlnorm(1,theta,1)***/, the counterpart to (i)

          block_type = new_block_info[[1]]
          number_to_pass_to_extract_block = new_block_info[[2]]
          block_name = new_block_info[[3]]
          is_custom = new_block_info[[4]]
          block_function = new_block_info[[5]]
          factor_number = new_block_info[[6]]
          transition_model_number = new_block_info[[7]]
          potential_function_number = new_block_info[[8]]
          is_proposal_number = new_block_info[[9]]
          mh_proposal_number = new_block_info[[10]]
          unadjusted_proposal_number = new_block_info[[11]]
          imh_proposal_number = new_block_info[[12]]
          m_proposal_number = new_block_info[[13]]
          enk_transform_number = new_block_info[[14]]
          transition_proposal_number = new_block_info[[15]]
          data_number = new_block_info[[16]]
          #reinforce_gradient_number = new_block_info[[17]]
          method_number = new_block_info[[17]]

        }
      }
    }

    if ( (pre_blocks) || ( (in_block==TRUE) && (starting_block_flag==FALSE) && (is_custom==TRUE) ) )
    {
      block_code = paste(block_code,line,sep="\n")
    }

    # if (in_block==FALSE)
    # {
    #   header = paste(header,line,sep="\n")
    # }

  }

  if (in_block==TRUE)
  {
    # ignore block if block number is not positive
    if (number_to_pass_to_extract_block>0)
    {
      blocks = extract_block(blocks,block_type,block_name,number_to_pass_to_extract_block,line_counter,block_code,block_function,is_custom,constants,R_functions,external_packages,julia_bin_dir,julia_required_libraries,fileConn,verify_cpp_function_types,nesting_level,keep_temporary_recipe_code,print_block_ends,source_directories)

      if (print_block_ends==TRUE)
      {
        if ( (factor_number!=0) && (factor_number==length(blocks[["factor"]])) )
        {
          print_factor_info(length(blocks[["factor"]]),blocks,line_counter)
        }
        if ( (transition_model_number!=0) && (transition_model_number==length(blocks[["transition_model"]])) )
        {
          print_transition_model_info(length(blocks[["transition_model"]]),blocks,line_counter)
        }
        if ( (potential_function_number!=0) && (potential_function_number==length(blocks[["potential_function"]])) )
        {
          print_potential_function_info(length(blocks[["potential_function"]]),blocks,line_counter)
        }
        if ( (is_proposal_number!=0) && is_proposal_number==length(blocks[["is_proposal"]]))
        {
          print_is_proposal_info(length(blocks[["is_proposal"]]),blocks,line_counter)
        }
        if ( (mh_proposal_number!=0) && mh_proposal_number==length(blocks[["mh_proposal"]]))
        {
          print_mh_proposal_info(length(blocks[["mh_proposal"]]),blocks,line_counter)
        }
        if ( (unadjusted_proposal_number!=0) && unadjusted_proposal_number==length(blocks[["unadjusted_proposal"]]))
        {
          print_unadjusted_proposal_info(length(blocks[["unadjusted_proposal"]]),blocks,line_counter)
        }
        if ( (imh_proposal_number!=0) && imh_proposal_number==length(blocks[["imh_proposal"]]))
        {
          print_imh_proposal_info(length(blocks[["imh_proposal"]]),blocks,line_counter)
        }
        if ( (m_proposal_number!=0) && m_proposal_number==length(blocks[["m_proposal"]]))
        {
          print_m_proposal_info(length(blocks[["m_proposal"]]),blocks,line_counter)
        }
        if ( (enk_transform_number!=0) && (enk_transform_number==length(blocks[["enk_transform"]])) )
        {
          print_enk_transform_info(length(blocks[["enk_transform"]]),blocks,line_counter)
        }
        if ( (transition_proposal_number!=0) && (transition_proposal_number==length(blocks[["transition_proposal"]])) )
        {
          print_transition_proposal_info(length(blocks[["transition_proposal"]]),blocks,line_counter)
        }
        if ( (data_number!=0) && (data_number==length(blocks[["data"]])) )
        {
          print_data_info(length(blocks[["data"]]),blocks,line_counter)
        }
        #if ( (reinforce_gradient_number!=0) && (reinforce_gradient_number==length(blocks[["reinforce_gradient"]])) )
        #{
        #  print_reinforce_gradient_info(length(blocks[["reinforce_gradient"]]),blocks,line_counter)
        #}
        if ( (method_number!=0) && (method_number==length(blocks[["method"]])) )
        {
          print_method_info(length(blocks[["method"]]),blocks,line_counter)
        }
      }

    }
  }

  close(the_file); the_file_open = FALSE

  if (!is.null(.ilike_env$recorded_blocks))
    return(.ilike_env$recorded_blocks)

  if (verify_cpp_function_types)
  {
    blocks = check_types(blocks)
  }

  close(fileConn); fileConn_open = FALSE

  # A model made only of built-in (ilike::) blocks generates no C++ functions;
  # there is nothing to compile (and sourceCpp would warn that it found no
  # exported functions).
  if (file.exists(model_for_compilation_name) &&
      !any(grepl("[[Rcpp::export]]", readLines(model_for_compilation_name, warn = FALSE), fixed = TRUE)))
  {
    unlink(model_for_compilation_name)
  }

  # Whether any generated function calls R (R expressions, and R, Python or
  # Julia functions, which are reached through R): such models cannot be run
  # in parallel threads (dev/plan.md 2.6a, G4).
  uses_r_functions = file.exists(model_for_compilation_name) &&
    any(grepl("Environment::global_env()", readLines(model_for_compilation_name, warn = FALSE), fixed = TRUE))

  if (file.exists(model_for_compilation_name))
    source_generated_cpp(model_for_compilation_name, filenames)

  # Cleanup of temporary files is handled by on.exit() registered at creation.

  for (i in 1:length(blocks))
  {
    for (j in 1:length(blocks[[i]]))
    {
      if (length(blocks[[i]][[j]])>0)
      {
        for (k in 1:length(blocks[[i]][[j]]))
        {
          if ( is.character(blocks[[i]][[j]][[k]]) && grepl("XPtr",blocks[[i]][[j]][[k]]) )
          {
            blocks[[i]][[j]][[k+1]] = get(blocks[[i]][[j]][[k]])()
          }
        }
      }
    }
  }

  blocks = strip_out_xptr_stuff(blocks)
  blocks$uses_r_functions = uses_r_functions

  return(blocks)
}

# expect input for each block in one of the following forms:
# (a) /***evaluate_log_prior***/, followed by a C++ function
# (b) /***evaluate_log_prior,n***/, in the case of a model with multiple factors, where this is the nth factor
# (c) /***prior,norm,tau,0,1***/, to use a normal distribution with parameters 0 and 1
# (d) /***prior,n,norm,tau,0,1***/, to use a normal distribution with parameters 0 and 1, in the case of a model with multiple factors, where this is the nth factor

# expect input for each block in one of the following forms:
# (a) /***evaluate_log_prior***/, followed by a C++ function
# (b) /***evaluate_log_prior,n***/, in the case of a model with multiple factors, where this is the nth factor
# (c) /***prior,ilike::lnorm(tau,1,1)***/, to use a lognormal distribution with parameters 1 and 1
# (d) /***prior,n,ilike::lnorm(tau,1,1)***/, to use a lognormal distribution with parameters 1 and 1, in the case of a model with multiple factors, where this is the nth factor
# (e) /***evaluate_log_prior,dlnorm(tau,1,1,TRUE)***/, so that we extract the named argument from the parameters read into the function, and input the other arguments, in this order, in to dlnorm (dlnorm in this case is a base R function, but it could be a user defined one in an R, python or julia file)
# (f) /***evaluate_log_prior,n,dlnorm(tau,1,1,TRUE)***/, is the same case as (e), except that we have a model with multiple factors and this is the nth factor
# (g) /***evaluate_log_likelihood,n,dnorm(data$y,0,recip(sqrt(tau)),TRUE)***/
# (h) /***simulate_prior,tau=rlnorm(1,1,1)***/, when we simulate a variable
# (i) /***simulate_prior,1,theta=rlnorm(1,theta,1)***/, for simulations that involve multiple steps
# (j) /***simulate_prior,2,tau=rlnorm(1,theta,1)***/, the counterpart to (i)
