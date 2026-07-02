#' @importFrom foreach %dopar%
NULL

# 1. 문항 모수 추정 (전체 문항)

#' Calibrate item parameters under the 3PLM
#' @export
est_item_par = function(Y) {
  fit = irtQ::est_irt(
    data = Y, D = 1.702, model = "3PLM", cats = 2,
    item.id = colnames(Y), group.mean = 0, group.var = 1,
    EmpHist = FALSE,
    use.aprior = TRUE,
    use.gprior = TRUE,
    aprior = list(dist = "lnorm", params = c(0.0, 0.5)),
    gprior = list(dist = "beta", params = c(5, 17)),
    Etol = 0.0001, MaxE = 3000, se = FALSE, verbose = TRUE
  )

  par.est = fit$par.est

  elm_item = irtQ:::breakdown(par.est)

  return(list(
    fit=fit,
    par.est=par.est,
    elm_item=elm_item))
}

# 2. 능력모수 추정.
calc_resid_pure = function(Y_node, Y_node_pure, par.est_pure, elm_item) {
  theta_pure = irtQ::est_score(
    x = par.est_pure,
    data = Y_node_pure,
    D = 1.702,
    method = "MLF",
    range = c(-4, 4),
    se = FALSE
  )$est.theta

  pred_pure  = irtQ:::trace(elm_item, theta_pure, D = 1.702)$icc
  resid_pure = as.matrix(Y_node) - pred_pure

  return(list(resid_pure = resid_pure, pred_pure = pred_pure))
}

# 3. best split 탐색
get_best_p_pure = function(X_node, node_cache_pure, target_item, min_n = 30) {
  best_p_pure = Inf
  best_split_pure = NULL

  resid_full_pure = node_cache_pure$resid_pure
  pred_full_pure  = node_cache_pure$pred_pure

  for (var in names(X_node)) {
    x_var = X_node[[var]]
    split_points = sort(unique(x_var))
    split_points = split_points[-length(split_points)]

    if (length(split_points) == 0) next

    for (sp in split_points) {
      left_idx  = which(x_var <= sp)
      right_idx = which(x_var > sp)

      if (length(left_idx) < min_n || length(right_idx) < min_n) next

      rdifr_pure = mean(resid_full_pure[left_idx, target_item]) - mean(resid_full_pure[right_idx, target_item])

      var_left_pure  = sum(pred_full_pure[left_idx, target_item] * (1 - pred_full_pure[left_idx, target_item])) / length(left_idx)^2
      var_right_pure = sum(pred_full_pure[right_idx, target_item] * (1 - pred_full_pure[right_idx, target_item])) / length(right_idx)^2
      var_rdifr_pure = var_left_pure + var_right_pure

      if (!is.finite(var_rdifr_pure) || var_rdifr_pure <= 0) next

      z = rdifr_pure / sqrt(var_rdifr_pure)
      p_pure = 2 * stats::pnorm(abs(z), lower.tail = FALSE)

      if (p_pure < best_p_pure) {
        best_p_pure = p_pure
        best_split_pure = list(variable = var, threshold = sp, left_idx = left_idx, right_idx = right_idx, p_pure = p_pure)
      }
    }
  }
  return(best_split_pure)
}

# 4. 순열검정
find_best_split_pure = function(Y_node, X_node, Y_node_pure,
                                par.est_pure, elm_item,
                                target_item,
                                alpha = 0.05,
                                nperm = 1000,
                                min_n = 30) {

  node_cache_pure = calc_resid_pure(
    Y_node = Y_node,
    Y_node_pure = Y_node_pure,
    par.est_pure = par.est_pure,
    elm_item = elm_item
  )

  best_pure = get_best_p_pure(
    X_node = X_node,
    node_cache_pure = node_cache_pure,
    target_item = target_item,
    min_n = min_n
  )

  if (is.null(best_pure)) return(NULL)

  perm_min_p_pure = sapply(1:nperm, function(k) {

    perm_idx = sample.int(nrow(X_node))
    X_perm = X_node[perm_idx, , drop = FALSE]
    rownames(X_perm) = NULL

    perm_best_pure = get_best_p_pure(
      X_node = X_perm,
      node_cache_pure = node_cache_pure,
      target_item = target_item,
      min_n = min_n
    )

    if (is.null(perm_best_pure)) return(1)
    return(perm_best_pure$p_pure)
  })

  perm_p_pure = (sum(perm_min_p_pure <= best_pure$p_pure) + 1) / (nperm + 1)

  if (perm_p_pure > alpha) return(NULL)

  best_pure$perm_p_pure = perm_p_pure

  return(best_pure)
}

# 5. 루트 공유 함수
find_best_split_root_shared_pure = function(Y_node, Y_node_pure, X_node,
                                            par.est_pure, elm_item,
                                            nitem = ncol(Y_node),
                                            alpha = 0.05,
                                            nperm = 1000,
                                            min_n = 30) {

  cat("\n 정화된 루트 순열검정 시작 (nperm =", nperm, ")...\n")


  node_cache_pure = calc_resid_pure(
    Y_node = Y_node,
    Y_node_pure = Y_node_pure,
    par.est_pure = par.est_pure,
    elm_item = elm_item
  )

  pb = utils::txtProgressBar(max = nitem, style = 3)
  progress = function(n) utils::setTxtProgressBar(pb, n)
  opts = list(progress = progress)

  results = foreach::foreach(
    target_item = 1:nitem,
    .packages = "irtQ",
    .export = c("get_best_p_pure"),
    .options.snow = opts
  ) %dopar% {

    best_split_pure = get_best_p_pure(
      X_node = X_node,
      node_cache_pure = node_cache_pure,
      target_item = target_item,
      min_n = min_n
    )

    if (is.null(best_split_pure)) return(NULL)

    perm_min_p_pure = sapply(1:nperm, function(k) {

      perm_idx = sample.int(nrow(X_node))
      X_perm = X_node[perm_idx, , drop = FALSE]
      rownames(X_perm) = NULL

      perm_best_pure = get_best_p_pure(
        X_node = X_perm,
        node_cache_pure = node_cache_pure,
        target_item = target_item,
        min_n = min_n
      )

      if (is.null(perm_best_pure)) return(1)
      return(perm_best_pure$p_pure)
    })

    perm_p_pure = (sum(perm_min_p_pure <= best_split_pure$p_pure) + 1) / (nperm + 1)

    if (perm_p_pure <= alpha) {
      best_split_pure$perm_p_pure = perm_p_pure
      return(best_split_pure)
    } else {
      return(NULL)
    }
  }

  close(pb)

  names(results) = colnames(Y_node)
  return(results)
}

# 6. RDIF_R식 순차 정화 함수

#' Sequential purification for the RDIF_R Tree
#' @export
sequential_purify_tree = function(Y, X,
                                  par.est_full,
                                  elm_item_full,
                                  alpha = 0.05,
                                  nperm = 1000,
                                  min_n = 30,
                                  max_iter = 20) {

  nitem = ncol(Y)
  all_items = seq_len(nitem)

  max_iter = min(max_iter, nitem - 1)

  anchor_items = all_items
  dif_items = integer(0)
  history = list()

  for (iter in seq_len(max_iter)) {

    cat("\n==============================\n")
    cat("순차 정화 반복:", iter, "\n")
    cat("현재 anchor 문항 수:", length(anchor_items), "/", nitem, "\n")
    cat("==============================\n")

    Y_anchor = Y[, anchor_items, drop = FALSE]

    par.est_pure_iter = par.est_full[anchor_items, , drop = FALSE]

    res_iter = find_best_split_root_shared_pure(
      Y_node = Y,
      Y_node_pure = Y_anchor,
      X_node = X,
      par.est_pure = par.est_pure_iter,
      elm_item = elm_item_full,
      nitem = nitem,
      alpha = alpha,
      nperm = nperm,
      min_n = min_n
    )

    detected_items = which(sapply(res_iter, function(x) !is.null(x)))

    new_detected = setdiff(detected_items, dif_items)

    new_detected = intersect(new_detected, anchor_items)

    if (length(new_detected) == 0) {
      cat("새로 제거할 DIF 문항 없음. 순차 정화 종료.\n")
      break
    }

    p_table = data.frame(
      item = new_detected,
      item_name = colnames(Y)[new_detected],
      perm_p = sapply(res_iter[new_detected], function(x) x$perm_p_pure),
      raw_p = sapply(res_iter[new_detected], function(x) x$p_pure)
    )

    p_table = p_table[order(p_table$perm_p, p_table$raw_p), ]
    remove_item = p_table$item[1]

    cat("제거 문항:", colnames(Y)[remove_item],
        "| perm_p =", p_table$perm_p[1],
        "| raw_p =", p_table$raw_p[1], "\n")

    dif_items = sort(unique(c(dif_items, remove_item)))
    anchor_items = setdiff(all_items, dif_items)

    history[[iter]] = list(
      res = res_iter,
      detected_items = detected_items,
      new_detected = new_detected,
      p_table = p_table,
      removed_item = remove_item,
      removed_item_name = colnames(Y)[remove_item],
      anchor_items = anchor_items,
      dif_items = dif_items
    )
  }

  Y_pure_final = Y[, anchor_items, drop = FALSE]
  par.est_pure_final = par.est_full[anchor_items, , drop = FALSE]


  return(list(
    dif_items = dif_items,
    dif_item_names = colnames(Y)[dif_items],
    anchor_items = anchor_items,
    anchor_item_names = colnames(Y)[anchor_items],
    Y_pure = Y_pure_final,
    par.est_pure = par.est_pure_final,
    history = history
  ))
}

# 7. 자식 노드 성장
grow_tree_pure = function(Y_node, Y_node_pure, X_node,
                          par.est_pure, elm_item,
                          target_item,
                          alpha = 0.05,
                          nperm = 1000,
                          depth = 2,
                          max_depth = 3,
                          min_n = 30) {

  if (depth > max_depth) {
    return(list(dif = FALSE, n = nrow(Y_node), depth = depth))
  }

  if (nrow(Y_node) < 2 * min_n) {
    return(list(dif = FALSE, n = nrow(Y_node), depth = depth))
  }

  best_split = find_best_split_pure(
    Y_node = Y_node,
    X_node = X_node,
    Y_node_pure = Y_node_pure,
    par.est_pure = par.est_pure,
    elm_item = elm_item,
    target_item = target_item,
    alpha = alpha,
    nperm = nperm,
    min_n = min_n
  )

  if (is.null(best_split)) return(list(dif = FALSE, n = nrow(Y_node), depth = depth))

  left_idx  = best_split$left_idx
  right_idx = best_split$right_idx

  return(list(
    dif = TRUE,
    depth = depth,
    n = nrow(Y_node),
    variable = best_split$variable,
    threshold = best_split$threshold,
    p_pure = best_split$p_pure,
    perm_p_pure = best_split$perm_p_pure,

    left = grow_tree_pure(
      Y_node = Y_node[left_idx, , drop = FALSE],
      Y_node_pure = Y_node_pure[left_idx, , drop = FALSE],
      X_node = X_node[left_idx, , drop = FALSE],
      par.est_pure = par.est_pure,
      elm_item = elm_item,
      target_item = target_item,
      alpha = alpha,
      nperm = nperm,
      depth = depth + 1,
      max_depth = max_depth,
      min_n = min_n
    ),

    right = grow_tree_pure(
      Y_node = Y_node[right_idx, , drop = FALSE],
      Y_node_pure = Y_node_pure[right_idx, , drop = FALSE],
      X_node = X_node[right_idx, , drop = FALSE],
      par.est_pure = par.est_pure,
      elm_item = elm_item,
      target_item = target_item,
      alpha = alpha,
      nperm = nperm,
      depth = depth + 1,
      max_depth = max_depth,
      min_n = min_n
    )
  ))
}

# 8. 이미 계산된 루트 노드 split을 받아서 아래로 자식 노드 확장
grow_tree_with_shared_root_pure = function(Y, Y_pure, X,
                                           par.est_pure, elm_item,
                                           target_item,
                                           root_best_split,
                                           alpha = 0.05,
                                           nperm = 1000,
                                           max_depth = 3,
                                           min_n = 30) {

  if (is.null(root_best_split)) {
    return(list(
      dif = FALSE,
      reason = "no_root_split",
      depth = 1,
      n = nrow(Y)
    ))
  }


  left_idx  = root_best_split$left_idx
  right_idx = root_best_split$right_idx

  return(list(
    dif = TRUE,
    depth = 1,
    n = nrow(Y),
    variable = root_best_split$variable,
    threshold = root_best_split$threshold,
    p_pure = root_best_split$p_pure,
    perm_p_pure = root_best_split$perm_p_pure,

    left = grow_tree_pure(
      Y_node = Y[left_idx, , drop = FALSE],
      Y_node_pure = Y_pure[left_idx, , drop = FALSE],
      X_node = X[left_idx, , drop = FALSE],
      par.est_pure = par.est_pure,
      elm_item = elm_item,
      target_item = target_item,
      alpha = alpha,
      nperm = nperm,
      depth = 2,
      max_depth = max_depth,
      min_n = min_n
    ),

    right = grow_tree_pure(
      Y_node = Y[right_idx, , drop = FALSE],
      Y_node_pure = Y_pure[right_idx, , drop = FALSE],
      X_node = X[right_idx, , drop = FALSE],
      par.est_pure = par.est_pure,
      elm_item = elm_item,
      target_item = target_item,
      alpha = alpha,
      nperm = nperm,
      depth = 2,
      max_depth = max_depth,
      min_n = min_n
    )
  ))
}

# 9. 최종 Tree 실행 함수

#' Fit RDIF_R Trees for all items
#' @export
rdif_tree_parallel_root_shared_pure = function(Y, Y_pure, X,
                                               par.est_pure, elm_item,
                                               alpha = 0.05,
                                               nperm = 1000,
                                               max_depth = 3,
                                               min_n=30) {
  nitem = ncol(Y)

  cat("\n 정화 후 루트 노드 공통 계산 시작...\n")
  root_best_splits = find_best_split_root_shared_pure(
    Y_node = Y,
    Y_node_pure = Y_pure,
    X_node = X,
    par.est_pure = par.est_pure,
    elm_item = elm_item,
    nitem = nitem,
    alpha = alpha,
    nperm = nperm,
    min_n = min_n
  )
  cat("정화 후 루트 노드 공통 계산 완료\n")


  dif_items = which(sapply(root_best_splits, function(x) !is.null(x)))

  results = vector("list", nitem)
  names(results) = colnames(Y)

  for (i in 1:nitem) {
    results[[i]] = list(dif = FALSE)
  }

  if (length(dif_items) == 0) {
    cat(" 정화 후 DIF 의심 문항 없음. 종료.\n")
    return(results)
  } else {
    cat("정화 후 DIF 의심 문항:",
        length(dif_items), "개 :",
        paste(colnames(Y)[dif_items], collapse = ", "), "\n\n")
  }

  pb = utils::txtProgressBar(max = length(dif_items), style = 3)
  progress = function(n) utils::setTxtProgressBar(pb, n)
  opts = list(progress = progress)

  cat("병렬 tree 확장 시작 (총", length(dif_items), "개 문항)\n")

  dif_results = foreach::foreach(
    item = dif_items,
    .packages = "irtQ",
    .export = c(
      "calc_resid_pure",
      "get_best_p_pure",
      "find_best_split_pure",
      "grow_tree_pure",
      "grow_tree_with_shared_root_pure"
    ),
    .options.snow = opts
  ) %dopar% {

    grow_tree_with_shared_root_pure(
      Y = Y,
      Y_pure = Y_pure,
      X = X,
      par.est_pure = par.est_pure,
      elm_item = elm_item,
      target_item = item,
      root_best_split = root_best_splits[[item]],
      alpha = alpha,
      nperm = nperm,
      max_depth = max_depth,
      min_n=min_n
    )
  }
  close(pb)

  for (i in seq_along(dif_items)) {
    results[[dif_items[i]]] = dif_results[[i]]
  }

  return(results)
}

# 10. 최종 실행 및 출력

#' Print an RDIF_R tree structure
#' @export
print_tree = function(tree, depth = 0) {
  indent = paste(rep("  ", depth), collapse = "")

  if (!isTRUE(tree$dif)) return(invisible(NULL))

  cat(indent, "L [Split] var:", tree$variable,
      "| threshold:", tree$threshold,
      "| p:", round(tree$perm_p_pure, 4), "\n")

  if (!is.null(tree$left) && tree$left$dif) {
    cat(indent, "  [Left]\n")
    print_tree(tree$left, depth + 1)
  }

  if (!is.null(tree$right) && tree$right$dif) {
    cat(indent, "  [Right]\n")
    print_tree(tree$right, depth + 1)
  }
}

get_or_na = function(x, name) {
  if (!is.null(x[[name]])) return(x[[name]])
  return(NA)
}

# 11. Tree 구조를 표 형태로 변환하는 함수

#' Convert an RDIF_R tree to a data frame
#' @export
extract_tree_table = function(tree, item_name, path = "root") {

  if (!isTRUE(tree$dif)) return(NULL)

  current = data.frame(
    item = item_name,
    path = path,
    depth = get_or_na(tree, "depth"),
    n = get_or_na(tree, "n"),
    variable = get_or_na(tree, "variable"),
    threshold = get_or_na(tree, "threshold"),
    raw_p = get_or_na(tree, "p_pure"),
    perm_p = get_or_na(tree, "perm_p_pure"),
    stringsAsFactors = FALSE
  )

  left_tbl = NULL
  right_tbl = NULL

  if (!is.null(tree$left)) {
    left_tbl = extract_tree_table(
      tree = tree$left,
      item_name = item_name,
      path = paste0(path, "/Left")
    )
  }

  if (!is.null(tree$right)) {
    right_tbl = extract_tree_table(
      tree = tree$right,
      item_name = item_name,
      path = paste0(path, "/Right")
    )
  }

  out = do.call(rbind, Filter(Negate(is.null), list(current, left_tbl, right_tbl)))
  return(out)
}

# 12. Tree 구조 시각화

#' Plot a single RDIF_R tree
#' @export
plot_tree_single = function(tree, item_name) {

  if (!requireNamespace("DiagrammeR", quietly = TRUE)) {
    stop("This function requires the 'DiagrammeR' package. ",
         "Install it with: install.packages('DiagrammeR')")
  }

  env = new.env(); env$cnt = 0
  new_id = function() { env$cnt = env$cnt + 1; paste0("nd", env$cnt) }

  clean_var = function(v) gsub("\\.", " ", v)

  build = function(node) {
    id = new_id()
    nodes = c(); edges = c()

    if (isTRUE(node$dif)) {
      lbl = sprintf("n = %d\\nperm p = %.6f", node$n, node$perm_p_pure)
      nodes = c(nodes, sprintf(
        '%s [fillcolor="#5B9BD5", fontcolor="black", label="%s",
             shape=box, style="filled,rounded", width=1.8, height=0.7, fontsize=16]',
        id, lbl))

      if (!is.null(node$left)) {
        lr = build(node$left)
        nodes = c(nodes, lr$nodes); edges = c(edges, lr$edges)
        edges = c(edges, sprintf('%s -> %s [label="%s <= %g", fontsize=11]',
                                 id, lr$id, clean_var(node$variable), node$threshold))
      }
      if (!is.null(node$right)) {
        rr = build(node$right)
        nodes = c(nodes, rr$nodes); edges = c(edges, rr$edges)
        edges = c(edges, sprintf('%s -> %s [label="%s > %g", fontsize=11]',
                                 id, rr$id, clean_var(node$variable), node$threshold))
      }
    } else {
      lbl = sprintf("n = %d", node$n)
      nodes = c(nodes, sprintf(
        '%s [fillcolor="#D3D3D3", fontcolor="black", label="%s",
             shape=box, style="filled,rounded", width=1.1, height=0.5, fontsize=16]',
        id, lbl))
    }

    list(id = id, nodes = nodes, edges = edges)
  }

  st = build(tree)
  body = paste(c(st$nodes, st$edges), collapse = "\n  ")

  title = paste0(item_name, "\\n\\n")

  dot = sprintf(
    'digraph tree {
  graph [rankdir=TB, fontname="Arial", bgcolor="#EBEBEB", splines=line,
         label="%s", labelloc="t", fontsize=18,
         nodesep=0.6, ranksep=0.8, pad="0.3,0.3"]
  edge  [fontname="Arial", fontsize=11, arrowsize=0.8,
         arrowhead=vee, color="#555555", penwidth=1.5]
  %s
}', title, body)

  DiagrammeR::grViz(dot)
}


# 13. 모든 DIF 문항의 트리를 한 번에 그리는 함수

#' Plot all DIF item trees
#' @export
plot_all_trees = function(tree_res) {
  dif_items = names(tree_res)[sapply(tree_res, function(x) isTRUE(x$dif))]

  if (length(dif_items) == 0) {
    message("No DIF items to plot.")
    return(invisible(NULL))
  }

  plots = lapply(dif_items, function(item) {
    plot_tree_single(tree_res[[item]], item)
  })
  names(plots) = dif_items
  return(plots)
}
