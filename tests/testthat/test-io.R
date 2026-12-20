test_that("read_clonal and write_clonal round-trip TSV", {
    x <- data.frame(clone_id = c("c1", "c2", "c3"),
                    sequence = c("ACGT", "ACGG", "TTAA"),
                    size = c(2L, 1L, 5L),
                    note = c("a", "c", "d"),
                    stringsAsFactors = FALSE)
    f <- tempfile(fileext = ".tsv")
    on.exit(unlink(f), add = TRUE)
    expect_identical(write_clonal(x, f), f)
    y <- read_clonal(f)
    expect_s3_class(y, "data.frame")
    expect_identical(names(y), names(x))
    expect_equal(y, x)
})

test_that("read_clonal and write_clonal round-trip CSV with commas", {
    x <- data.frame(clone_id = c("c1", "c2"),
                    note = c("a,b", "plain"),
                    size = c(2L, 1L),
                    stringsAsFactors = FALSE)
    f <- tempfile(fileext = ".CSV")
    on.exit(unlink(f), add = TRUE)
    write_clonal(x, f)
    y <- read_clonal(f)
    expect_identical(names(y), names(x))
    expect_equal(y, x)
})

test_that("explicit sep overrides extension inference", {
    x <- data.frame(a = c("x", "y"), b = c("one", "two"),
                    stringsAsFactors = FALSE)
    f_csv <- tempfile(fileext = ".csv")
    f_txt <- tempfile(fileext = ".txt")
    on.exit(unlink(c(f_csv, f_txt)), add = TRUE)
    write_clonal(x, f_csv, sep = "|")
    y <- read_clonal(f_csv, sep = "|")
    expect_equal(y, x)

    write_clonal(x, f_txt, sep = ",")
    y2 <- read_clonal(f_txt, sep = ",")
    expect_equal(y2, x)
})

test_that("dots override read/write defaults", {
    x <- data.frame(a = c(1, NA), b = c("x", "y"),
                    stringsAsFactors = FALSE)
    f <- tempfile(fileext = ".tsv")
    on.exit(unlink(f), add = TRUE)
    write_clonal(x, f, na = "NA_VALUE")
    expect_true(any(grepl("NA_VALUE", readLines(f), fixed = TRUE)))
    y <- read_clonal(f, na.strings = "NA_VALUE")
    expect_true(is.na(y$a[2]))

    f2 <- tempfile(fileext = ".tsv")
    on.exit(unlink(f2), add = TRUE)
    x2 <- data.frame(a = c("x,y", "z"), stringsAsFactors = FALSE)
    write_clonal(x2, f2, quote = TRUE)
    expect_true(any(grepl("\"x,y\"", readLines(f2), fixed = TRUE)))
    y2 <- read_clonal(f2, quote = "\"")
    expect_equal(y2, x2)
})

test_that("read_clonal errors for a missing file", {
    f <- tempfile(fileext = ".tsv")
    expect_false(file.exists(f))
    expect_error(read_clonal(f), "does not exist")
})

test_that("write_clonal to console does not error", {
    x <- data.frame(a = 1:2, b = c("x", "y"), stringsAsFactors = FALSE)
    out <- capture.output(res <- write_clonal(x, file = ""))
    expect_identical(res, "")
    expect_true(length(out) > 0)
})
