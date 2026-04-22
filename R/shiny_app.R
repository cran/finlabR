# ============================================================
#  R/shiny_app.R  -  Interactive Shiny Dashboard (FIXED)
# ============================================================

#' Launch the QuantPortR Interactive Dashboard
#'
#' @param host Character. Host address. Default "127.0.0.1".
#' @param port Integer. Port to listen on. Default 3838.
#' @param launch.browser Logical. Open browser on launch. Default TRUE.
#' @return No return value. Called for the side effect of launching a Shiny
#'   application. Internally this starts a Shiny app object and blocks the
#'   current R session until the app is stopped.
#' @export
run_quantportr_app <- function(host = "127.0.0.1", port = 3838,
                                launch.browser = TRUE) {
  shiny::runApp(.build_inline_app(),
                host = host, port = port,
                launch.browser = launch.browser)
}

.build_inline_app <- function() {

  ui <- bslib::page_navbar(
    title = "QuantPortR Dashboard",
    theme = bslib::bs_theme(version = 5, bootswatch = "darkly",
                             primary = "#4cc9f0", secondary = "#f72585"),

    # -- Tab 1: Data ------------------------------------------
    shiny::tabPanel("Data",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("Data Source"),
          shiny::selectInput("data_src","Source",
            c("Demo (Simulated)","Upload CSV")),
          shiny::conditionalPanel("input.data_src == 'Upload CSV'",
            shiny::fileInput("csv_file","Upload Returns CSV", accept=".csv")),
          shiny::conditionalPanel("input.data_src == 'Demo (Simulated)'",
            shiny::numericInput("n_assets","Assets", 5, 2, 20),
            shiny::numericInput("n_obs","Observations", 500, 100, 5000),
            shiny::numericInput("demo_seed","Seed", 42, 1, 9999),
            shiny::actionButton("gen_btn","Generate", class="btn-primary w-100 mt-2")),
          width = 280),
        bslib::card(bslib::card_header("Returns Preview"),
                    DT::DTOutput("returns_table")),
        bslib::card(bslib::card_header("Correlation Heatmap"),
                    shiny::plotOutput("heatmap_plot", height=400))
      )
    ),

    # -- Tab 2: MVO -------------------------------------------
    shiny::tabPanel("MVO",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("MVO Settings"),
          shiny::numericInput("mvo_rf","Risk-Free Rate", 0.02, 0, 0.2, 0.005),
          shiny::numericInput("mvo_pts","Frontier Points", 100, 20, 500),
          shiny::checkboxInput("mvo_short","Allow Short Selling", FALSE),
          shiny::actionButton("mvo_btn","Run MVO", class="btn-primary w-100 mt-2"),
          width = 260),
        bslib::layout_columns(
          bslib::card(bslib::card_header("Efficient Frontier"),
                      shiny::plotOutput("ef_plot", height=420)),
          bslib::card(bslib::card_header("Max Sharpe Weights"),
                      shiny::plotOutput("ms_weights_plot", height=420)),
          col_widths = c(7,5)),
        bslib::card(bslib::card_header("MVO Summary"),
                    shiny::verbatimTextOutput("mvo_summary_txt"))
      )
    ),

    # -- Tab 3: CVaR / Risk Parity ----------------------------
    shiny::tabPanel("CVaR / Risk Parity",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("CVaR Settings"),
          shiny::numericInput("cvar_alpha","Confidence Level", 0.95, 0.5, 0.999, 0.005),
          shiny::actionButton("cvar_btn","Minimise CVaR", class="btn-warning w-100 mt-2"),
          shiny::hr(),
          shiny::h5("Risk Parity"),
          shiny::actionButton("rp_btn","Run Risk Parity", class="btn-success w-100 mt-2"),
          width = 260),
        bslib::layout_columns(
          bslib::card(bslib::card_header("CVaR Distribution"),
                      shiny::plotOutput("cvar_dist_plot", height=380)),
          bslib::card(bslib::card_header("Risk Contributions"),
                      shiny::plotOutput("rc_plot", height=380)),
          col_widths = c(6,6)),
        bslib::card(bslib::card_header("CVaR/VaR Table"),
                    DT::DTOutput("cvar_table"))
      )
    ),

    # -- Tab 4: Options ---------------------------------------
    shiny::tabPanel("Options",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("Option Parameters"),
          shiny::numericInput("opt_S","Stock Price (S)", 100, 1, 10000),
          shiny::numericInput("opt_K","Strike (K)", 100, 1, 10000),
          shiny::numericInput("opt_T","Time to Expiry (T, yrs)", 1, 0.01, 10),
          shiny::numericInput("opt_r","Risk-Free Rate", 0.05, 0, 0.3, 0.005),
          shiny::numericInput("opt_sigma","Volatility (sigma)", 0.20, 0.01, 2, 0.01),
          shiny::numericInput("opt_n","Tree Steps", 50, 10, 500),
          shiny::selectInput("opt_type","Option Type", c("call","put")),
          shiny::numericInput("opt_nsim","MC Simulations", 50000, 1000, 500000),
          shiny::actionButton("opt_btn","Price Options", class="btn-primary w-100 mt-2"),
          width = 270),
        bslib::layout_columns(
          bslib::card(bslib::card_header("Price Results"),
                      shiny::verbatimTextOutput("opt_prices_txt")),
          bslib::card(bslib::card_header("Greeks"),
                      shiny::verbatimTextOutput("opt_greeks_txt")),
          col_widths = c(6,6)),
        bslib::layout_columns(
          bslib::card(bslib::card_header("Binomial Tree"),
                      shiny::plotOutput("tree_plot", height=400)),
          bslib::card(bslib::card_header("MC Paths"),
                      shiny::plotOutput("mc_paths_plot", height=400)),
          col_widths = c(6,6)),
        bslib::card(
          bslib::card_header("CLT Simulation (Large N)"),
          shiny::sliderInput("opt_nrep","Replications per sigma", 50, 500, 200, step=50),
          shiny::actionButton("clt_opt_btn","Run CLT Simulation", class="btn-secondary"),
          shiny::plotOutput("clt_opt_plot", height=350))
      )
    ),

    # -- Tab 5: Regimes ---------------------------------------
    shiny::tabPanel("Regimes",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("Regime Detection"),
          shiny::selectInput("asset_col","Asset Column", choices=NULL),
          shiny::numericInput("n_regimes","Num Regimes", 3, 2, 8),
          shiny::numericInput("reg_window","Rolling Window", 21, 5, 126),
          shiny::selectInput("reg_method","Method",
                             c("K-Means"="kmeans","EM / GMM"="em")),
          shiny::actionButton("reg_btn","Detect Regimes", class="btn-primary w-100 mt-2"),
          width = 260),
        bslib::card(bslib::card_header("Regime Timeline"),
                    shiny::plotOutput("regime_plot", height=350)),
        bslib::card(bslib::card_header("Regime Statistics"),
                    DT::DTOutput("regime_stats_tbl"))
      )
    ),

    # -- Tab 6: Monte Carlo -----------------------------------
    shiny::tabPanel("Monte Carlo",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("MC Settings"),
          shiny::numericInput("mc_npaths","Num Paths", 2000, 500, 20000),
          shiny::numericInput("mc_horizon","Horizon (days)", 252, 21, 2520),
          shiny::numericInput("mc_seed","Seed", 42, 1, 9999),
          shiny::checkboxInput("mc_hist","Use Historical Bootstrap", FALSE),
          shiny::actionButton("mc_btn","Run MC Simulation", class="btn-primary w-100 mt-2"),
          shiny::hr(),
          shiny::h5("CLT Demo"),
          shiny::actionButton("clt_btn","Run CLT Demo", class="btn-secondary w-100"),
          width = 270),
        bslib::layout_columns(
          bslib::card(bslib::card_header("Price Paths"),
                      shiny::plotOutput("mc_path_plot", height=380)),
          bslib::card(bslib::card_header("Return Distribution"),
                      shiny::plotOutput("mc_dist_plot", height=380)),
          col_widths = c(7,5)),
        bslib::card(bslib::card_header("CLT Demonstration"),
                    shiny::plotOutput("clt_demo_plot", height=350)),
        bslib::card(bslib::card_header("MC Statistics"),
                    shiny::verbatimTextOutput("mc_stats_txt"))
      )
    ),

    # -- Tab 7: PCA / t-SNE -----------------------------------
    shiny::tabPanel("PCA / t-SNE / UMAP",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("Dimensionality Reduction"),
          shiny::numericInput("dr_ncomp","PCA Components", 5, 2, 20),
          shiny::actionButton("pca_btn","Run PCA", class="btn-primary w-100 mt-2"),
          shiny::hr(),
          shiny::numericInput("tsne_perp","t-SNE Perplexity", 30, 5, 100),
          shiny::actionButton("tsne_btn","Run t-SNE", class="btn-warning w-100"),
          shiny::hr(),
          shiny::actionButton("km_cluster_btn","Run Asset Clustering",
                              class="btn-success w-100"),
          width = 260),
        bslib::layout_columns(
          bslib::card(bslib::card_header("Scree Plot"),
                      shiny::plotOutput("scree_plot", height=360)),
          bslib::card(bslib::card_header("PCA Biplot"),
                      shiny::plotOutput("pca_biplot", height=360)),
          col_widths = c(5,7)),
        bslib::layout_columns(
          bslib::card(bslib::card_header("t-SNE Embedding"),
                      shiny::plotOutput("embed_plot", height=380)),
          bslib::card(bslib::card_header("Asset Clusters Heatmap"),
                      shiny::plotOutput("clust_heat", height=380)),
          col_widths = c(6,6))
      )
    ),

    # -- Tab 8: Gradient Descent ------------------------------
    shiny::tabPanel("Gradient Descent",
      bslib::layout_sidebar(
        sidebar = bslib::sidebar(
          shiny::h5("GD Portfolio Optimisation"),
          shiny::selectInput("gd_obj","Objective",
                             c("Min Variance"="min_variance","Max Sharpe"="max_sharpe")),
          shiny::numericInput("gd_lr","Learning Rate", 0.01, 1e-5, 1, 1e-4),
          shiny::numericInput("gd_iter","Max Iterations", 2000, 100, 10000),
          shiny::numericInput("gd_mom","Momentum", 0.9, 0, 0.999, 0.01),
          shiny::actionButton("gd_btn","Run GD", class="btn-primary w-100 mt-2"),
          width = 260),
        bslib::layout_columns(
          bslib::card(bslib::card_header("Convergence"),
                      shiny::plotOutput("gd_conv_plot", height=380)),
          bslib::card(bslib::card_header("Optimal Weights"),
                      shiny::plotOutput("gd_wts_plot", height=380)),
          col_widths = c(7,5)),
        bslib::card(bslib::card_header("GD vs QP Comparison"),
                    shiny::verbatimTextOutput("gd_compare_txt"))
      )
    )
  ) # end page_navbar

  # -- SERVER -------------------------------------------------
  server <- function(input, output, session) {

    rv <- shiny::reactiveValues(R = NULL, nm = NULL)

    # -- Generate demo data ------------------------------------
    shiny::observeEvent(input$gen_btn, {
      set.seed(input$demo_seed)
      n  <- input$n_assets
      T_ <- input$n_obs
      nm <- paste0("Asset", seq_len(n))
      A  <- matrix(runif(n*n, -0.3, 0.9), n, n)
      Sig <- A %*% t(A) / n; diag(Sig) <- 1
      sg <- runif(n, 0.008, 0.025)
      Sig_s <- diag(sg) %*% Sig %*% diag(sg)
      L  <- chol(Sig_s)
      mu <- runif(n, 0.0001, 0.0008)
      Z  <- matrix(rnorm(T_*n), T_, n)
      R  <- sweep(Z %*% L, 2, mu, "+")
      colnames(R) <- nm
      rv$R  <- R
      rv$nm <- nm
      shiny::updateSelectInput(session, "asset_col", choices = nm)
    })

    # -- Upload CSV --------------------------------------------
    shiny::observeEvent(input$csv_file, {
      req(input$csv_file)
      R <- as.matrix(utils::read.csv(input$csv_file$datapath, row.names=1))
      rv$R  <- R
      rv$nm <- colnames(R)
      shiny::updateSelectInput(session, "asset_col", choices = rv$nm)
    })

    # -- Returns table -----------------------------------------
    output$returns_table <- DT::renderDT({
      req(rv$R)
      DT::datatable(round(as.data.frame(rv$R), 5),
                    options=list(pageLength=10, scrollX=TRUE))
    })

    # -- Heatmap -----------------------------------------------
    output$heatmap_plot <- shiny::renderPlot({
      req(rv$R)
      cor_mat <- cor(rv$R, use="pairwise.complete.obs")
      df <- reshape2::melt(cor_mat, varnames=c("V1","V2"), value.name="Corr")
      print(
        ggplot2::ggplot(df, ggplot2::aes(V1, V2, fill=Corr)) +
          ggplot2::geom_tile(colour="white") +
          ggplot2::geom_text(ggplot2::aes(label=round(Corr,2)), size=3) +
          ggplot2::scale_fill_gradient2(low="#2166ac", mid="white", high="#d6604d",
                                        midpoint=0, limits=c(-1,1)) +
          ggplot2::coord_fixed() +
          ggplot2::labs(title="Correlation Heatmap", x="", y="") +
          ggplot2::theme_minimal(base_size=12) +
          ggplot2::theme(axis.text.x=ggplot2::element_text(angle=45, hjust=1))
      )
    })

    # -- MVO ---------------------------------------------------
    mvo_result <- shiny::eventReactive(input$mvo_btn, {
      req(rv$R)
      compute_efficient_frontier(rv$R,
                                  n_points    = input$mvo_pts,
                                  allow_short = input$mvo_short,
                                  risk_free   = input$mvo_rf)
    })

    output$ef_plot <- shiny::renderPlot({
      req(mvo_result())
      ef  <- mvo_result()
      frt <- ef$frontier
      # Robust column detection: Risk OR Vol OR Volatility OR SD
      x_col <- intersect(c("Risk","Vol","Volatility","SD","risk","vol"),
                          names(frt))[1]
      y_col <- intersect(c("Return","Ret","return","ret"), names(frt))[1]
      s_col <- intersect(c("Sharpe","sharpe"), names(frt))[1]
      if (is.na(x_col) || is.na(y_col)) {
        plot(1, type="n", main="Frontier columns not recognised")
        return()
      }
      p <- ggplot2::ggplot(frt,
                           ggplot2::aes(x = .data[[x_col]], y = .data[[y_col]],
                                        colour = if (!is.na(s_col)) .data[[s_col]] else NULL)) +
        ggplot2::geom_line(linewidth=1.2) +
        ggplot2::labs(title="Efficient Frontier",
                      x="Annualised Volatility", y="Annualised Return",
                      colour="Sharpe") +
        ggplot2::theme_minimal(base_size=13)
      if (!is.na(s_col))
        p <- p + ggplot2::scale_color_gradient(low="#1a6faf", high="#f4a52d")
      print(p)
    })

    output$ms_weights_plot <- shiny::renderPlot({
      req(mvo_result())
      ms <- max_sharpe_portfolio(rv$R, risk_free=input$mvo_rf)
      df <- data.frame(Asset=names(ms$weights), Weight=as.numeric(ms$weights))
      df <- df[order(df$Weight, decreasing=TRUE),]
      df$Asset <- factor(df$Asset, levels=df$Asset)
      print(
        ggplot2::ggplot(df, ggplot2::aes(Asset, Weight, fill=Weight>0)) +
          ggplot2::geom_col() + ggplot2::coord_flip() +
          ggplot2::scale_fill_manual(values=c("TRUE"="#4cc9f0","FALSE"="#e63946"),
                                     guide="none") +
          ggplot2::labs(title="Max Sharpe Weights", x="", y="Weight") +
          ggplot2::theme_minimal(base_size=12)
      )
    })

    output$mvo_summary_txt <- shiny::renderPrint({
      req(mvo_result())
      mvo_summary(mvo_result(), risk_free=input$mvo_rf)
    })

    # -- CVaR --------------------------------------------------
    shiny::observeEvent(input$cvar_btn, {
      req(rv$R)
      w_eq <- rep(1/ncol(rv$R), ncol(rv$R))
      cv   <- var_cvar_analysis(rv$R, w_eq)
      output$cvar_dist_plot <- shiny::renderPlot({ print(cv$dist_plot) })
      output$cvar_table <- DT::renderDT({
        DT::datatable(cv$summary, options=list(pageLength=10))
      })
    })

    # -- Risk Parity -------------------------------------------
    shiny::observeEvent(input$rp_btn, {
      req(rv$R)
      rp <- risk_parity_portfolio(rv$R)
      output$rc_plot <- shiny::renderPlot({
        print(plot_risk_contribution(rp))
      })
    })

    # -- Options -----------------------------------------------
    opt_results <- shiny::eventReactive(input$opt_btn, {
      list(
        bs  = bs_option_price(input$opt_S, input$opt_K, input$opt_T,
                               input$opt_r, input$opt_sigma, input$opt_type),
        am  = american_option_binomial(input$opt_S, input$opt_K, input$opt_T,
                                        input$opt_r, input$opt_sigma,
                                        input$opt_n, input$opt_type),
        mc  = monte_carlo_option(input$opt_S, input$opt_K, input$opt_T,
                                  input$opt_r, input$opt_sigma,
                                  input$opt_nsim, 252, input$opt_type),
        gk  = option_greeks(input$opt_S, input$opt_K, input$opt_T,
                             input$opt_r, input$opt_sigma, input$opt_type)
      )
    })

    output$opt_prices_txt <- shiny::renderPrint({
      res <- opt_results()
      cat("===============================\n")
      cat("  OPTION PRICING RESULTS\n")
      cat("===============================\n\n")
      cat(sprintf("Black-Scholes   : %.4f\n", res$bs))
      cat(sprintf("Binomial (Euro) : %.4f\n", res$am$european_price))
      cat(sprintf("American        : %.4f\n", res$am$price))
      cat(sprintf("Early Premium   : %.4f\n", res$am$early_premium))
      cat(sprintf("Monte Carlo     : %.4f\n", res$mc$price))
      cat(sprintf("MC Std Error    : %.6f\n", res$mc$std_error))
      cat(sprintf("MC 95%% CI       : [%.4f, %.4f]\n",
                  res$mc$conf_interval[1], res$mc$conf_interval[2]))
    })

    output$opt_greeks_txt <- shiny::renderPrint({
      gk <- opt_results()$gk
      cat("===============================\n")
      cat("  OPTION GREEKS (BS)\n")
      cat("===============================\n\n")
      for (nm in names(gk)) cat(sprintf("  %-8s : %+.6f\n", nm, gk[nm]))
    })

    output$tree_plot <- shiny::renderPlot({
      n_small <- min(input$opt_n, 12)
      bt <- binomial_tree_option(input$opt_S, input$opt_K, input$opt_T,
                                  input$opt_r, input$opt_sigma,
                                  n_small, input$opt_type)
      print(plot_binomial_tree(bt, show="stock",
              title=sprintf("Binomial Tree (n=%d steps)", n_small)))
    })

    output$mc_paths_plot <- shiny::renderPlot({
      print(plot_option_simulation(opt_results()$mc))
    })

    shiny::observeEvent(input$clt_opt_btn, {
      output$clt_opt_plot <- shiny::renderPlot({
        res <- option_price_simulation(
          S = input$opt_S, K = input$opt_K, time_to_expiry = input$opt_T,
          r = input$opt_r, n_rep = input$opt_nrep, seed = 42)
        print(res$clt_plot)
      })
    })

    # -- Regimes -----------------------------------------------
    shiny::observeEvent(input$reg_btn, {
      req(rv$R, input$asset_col)
      r_col <- rv$R[, input$asset_col]
      res   <- detect_regimes(r_col, method=input$reg_method,
                               k=input$n_regimes, window=input$reg_window)
      output$regime_plot <- shiny::renderPlot({
        print(plot_regimes(res, title=paste("Regimes:", input$asset_col)))
      })
      output$regime_stats_tbl <- DT::renderDT({
        DT::datatable(regime_statistics(res), options=list(pageLength=10))
      })
    })

    # -- Monte Carlo -------------------------------------------
    shiny::observeEvent(input$mc_btn, {
      req(rv$R)
      r_port <- rowMeans(rv$R)
      T_     <- length(r_port)
      mu_p   <- mean(r_port, na.rm=TRUE)
      sg_p   <- sd(r_port,   na.rm=TRUE)

      # GBM simulation
      gbm_res <- gbm_simulation(S0=100, mu=mu_p*252, sigma=sg_p*sqrt(252),
                                 time_horizon=input$mc_horizon/252,
                                 n_paths=min(input$mc_npaths, 2000),
                                 seed=input$mc_seed)
      output$mc_path_plot <- shiny::renderPlot({
        print(plot_mc_paths(gbm_res, n_show=200,
                            title="Portfolio MC Price Paths"))
      })

      # Terminal return distribution via simple simulation
      set.seed(input$mc_seed)
      n_paths <- input$mc_npaths
      horizon <- input$mc_horizon
      if (input$mc_hist) {
        # Block bootstrap
        block_size <- 5
        n_blocks   <- ceiling(horizon / block_size)
        max_start  <- max(1L, T_ - block_size)      # guard against small T_
        sim_ret <- replicate(n_paths, {
          starts <- sample(seq_len(max_start), n_blocks, replace=TRUE)
          r_sim  <- unlist(lapply(starts, function(s)
                     r_port[s:min(s+block_size-1, T_)]))
          sum(r_sim[seq_len(min(horizon, length(r_sim)))]) / (horizon/252)
        })
      } else {
        sim_ret <- rnorm(n_paths, mu_p*252, sg_p*sqrt(252))
      }

      output$mc_dist_plot <- shiny::renderPlot({
        df <- data.frame(r=sim_ret)
        print(
          ggplot2::ggplot(df, ggplot2::aes(x=r)) +
            ggplot2::geom_histogram(fill="#4cc9f0", alpha=0.8, bins=80) +
            ggplot2::geom_vline(xintercept=quantile(sim_ret, 0.05),
                                colour="#e63946", linetype="dashed", linewidth=1) +
            ggplot2::labs(title="Terminal Return Distribution",
                          x="Annualised Return", y="Count") +
            ggplot2::theme_minimal(base_size=12)
        )
      })

      output$mc_stats_txt <- shiny::renderPrint({
        cat("=======================================\n")
        cat("   MONTE CARLO STATISTICS\n")
        cat("=======================================\n\n")
        cat(sprintf("  Paths            : %d\n", n_paths))
        cat(sprintf("  Horizon (days)   : %d\n", horizon))
        cat(sprintf("  Expected Return  : %.2f%%\n", mean(sim_ret)*100))
        cat(sprintf("  Volatility       : %.2f%%\n", sd(sim_ret)*100))
        cat(sprintf("  5th Percentile   : %.2f%%\n", quantile(sim_ret,.05)*100))
        cat(sprintf("  95th Percentile  : %.2f%%\n", quantile(sim_ret,.95)*100))
        cat(sprintf("  Prob of Profit   : %.1f%%\n", mean(sim_ret>0)*100))
      })
    })

    shiny::observeEvent(input$clt_btn, {
      req(rv$R)
      r_port  <- rowMeans(rv$R)
      clt_res <- clt_demonstration(r_port)
      output$clt_demo_plot <- shiny::renderPlot({ print(clt_res$clt_plot) })
    })

    # -- PCA / t-SNE -------------------------------------------
    shiny::observeEvent(input$pca_btn, {
      req(rv$R)
      pca <- portfolio_pca(rv$R, n_comp=input$dr_ncomp)
      output$scree_plot <- shiny::renderPlot({ print(scree_plot(pca)) })
      output$pca_biplot <- shiny::renderPlot({ print(plot_pca_biplot(pca)) })
    })

    shiny::observeEvent(input$tsne_btn, {
      req(rv$R)
      tsne <- portfolio_tsne(rv$R, perplexity=input$tsne_perp, n_iter=500)
      output$embed_plot <- shiny::renderPlot({
        print(plot_embedding(tsne, method="t-SNE"))
      })
    })

    shiny::observeEvent(input$km_cluster_btn, {
      req(rv$R)
      cl <- portfolio_asset_clustering(rv$R, k=3)
      output$clust_heat <- shiny::renderPlot({
        print(plot_asset_clusters(cl, type="heatmap"))
      })
    })

    # -- Gradient Descent --------------------------------------
    gd_result <- shiny::eventReactive(input$gd_btn, {
      req(rv$R)
      gradient_descent_portfolio(rv$R, objective=input$gd_obj,
                                  lr=input$gd_lr, max_iter=input$gd_iter,
                                  momentum=input$gd_mom)
    })

    output$gd_conv_plot <- shiny::renderPlot({
      print(plot_gd_convergence(gd_result()))
    })

    output$gd_wts_plot <- shiny::renderPlot({
      res <- gd_result()
      df  <- data.frame(Asset=names(res$weights), Weight=as.numeric(res$weights))
      df  <- df[order(df$Weight, decreasing=TRUE),]
      df$Asset <- factor(df$Asset, levels=df$Asset)
      print(
        ggplot2::ggplot(df, ggplot2::aes(Asset, Weight, fill=Weight)) +
          ggplot2::geom_col() + ggplot2::coord_flip() +
          ggplot2::scale_fill_gradient(low="#4cc9f0", high="#f72585", guide="none") +
          ggplot2::labs(title="GD Optimal Weights", x="", y="Weight") +
          ggplot2::theme_minimal(base_size=12)
      )
    })

    output$gd_compare_txt <- shiny::renderPrint({
      req(rv$R, gd_result())
      gd <- gd_result()
      qp <- if (input$gd_obj=="min_variance") min_variance_portfolio(rv$R)
            else max_sharpe_portfolio(rv$R)
      cat("===========================================\n")
      cat("  GRADIENT DESCENT  vs  QP SOLVER\n")
      cat("===========================================\n\n")
      cat(sprintf("  %-20s  %-10s  %-10s\n","Metric","GD","QP"))
      cat(sprintf("  %-20s  %-10.4f  %-10.4f\n","Ann. Return",gd$return,qp$return))
      cat(sprintf("  %-20s  %-10.4f  %-10.4f\n","Ann. Risk",  gd$risk,  qp$risk))
      if (!is.null(gd$sharpe))
        cat(sprintf("  %-20s  %-10.4f  %-10.4f\n","Sharpe",gd$sharpe,qp$sharpe))
      cat(sprintf("  %-20s  %-10d  %-10s\n","Iterations",gd$iterations,"N/A"))
      cat(sprintf("  %-20s  %-10s  %-10s\n","Converged",
                  as.character(gd$converged),"Yes"))
    })

  } # end server

  shiny::shinyApp(ui=ui, server=server)
}
