
#' log-normal batch correction
#'
#' @import dplyr
#' @param x data.frame of raw protein/lipid counts (i.e., not log-transformed)
#' @param batch character/factor of batch
#' @param conditions either data.frame or character vector describing using
#' experimental conditions
#' @param location_func Function used to calculate location of a protein/lipid
#' species for a given set of covariates and batch (e.g., `mean`)
#' @param scale_func Function used to calculate scale/dispersion of a
#' protein/lipid species for a given set of covariates and batch (e.g., `sd`)
#' @param return_verbose [logical] used for debugging; returns raw output
#' @return data.frame of ln-transformed and batch-corrected protein or lipid
#' counts; will have additional columns `batch` and columns in `conditions`
lnbc = function(x, batch, conditions,
                location_func=function(x) mean(x, trim=0.2),
                scale_func=sd,
                return_verbose=F) {
    if(max(x, na.rm=T) < 100) 
        stop("x appears to be log transformed already, give raw counts here")
    x = x %>%
        as.data.frame() %>%
        mutate(across(everything(), ~ log(.x)))
    original_conditions = conditions
    if(is.data.frame(conditions)) {
        conditions = conditions %>%
            mutate(across(everything(), as.character)) %>%
            rowwise() %>%
            mutate(helloworld=trimws(paste(across(everything()), collapse=" "))) %>%
            pull(helloworld) 
    } else {
        original_conditions = data.frame(condition=original_conditions)
    }
    batch = as.character(batch)
    control = Reduce(intersect, 
                     lapply(unique(batch), 
                            function(b) paste0(unique(conditions[batch == b]))))
    if(length(control) == 0) {
        stop("No condition that spans all batches found 
             that could be used as a control")
    } else if(length(control) > 1) {
        stop("Multiple conditions that span all batches found; 
             ambiguous control, exiting")
    } else {
        message("Using `", trimws(control), 
                "` as control group for batch correction")
    }
    res = lapply(x, function(feature) {
        new_feat = rep(NA, length(feature))
        batchlevels = unique(batch[!is.na(feature)])
        conditionlevels = unique(conditions[!is.na(conditions)])
        if(length(batchlevels) == 1) return(feature)
        tmp = sapply(batchlevels, function(b) {
            tmp = feature[batch == b & conditions == control]
            c(delta=location_func(tmp), 
              gamma=scale_func(tmp))
        }) 
        delta = tmp[1,]
        gamma = tmp[2,]
        delta = delta - median(delta)
        gamma = median(gamma) / gamma
        for(i in batchlevels) {
            s = batch == i & !is.na(feature)
            for(cond in conditionlevels) {
                s2 = s & conditions == cond
                if(sum(s2) == 0) next
                aXB = location_func(feature[s2])
                new_feat[s2] = (feature[s2] - aXB) * gamma[i] + aXB - delta[i]
            }
        }
        if(return_verbose) {
            return(list(delta=delta, gamma=gamma))
        }
        new_feat
    })
    if(return_verbose) {
        names(res) = colnames(x)
        return(res)
    }
    res = res %>% 
        bind_cols() %>%
        cbind(data.frame(batch=batch)) %>%
        relocate(batch)
    res = cbind(original_conditions, res)
    rownames(res) = rownames(x)
    res
}
