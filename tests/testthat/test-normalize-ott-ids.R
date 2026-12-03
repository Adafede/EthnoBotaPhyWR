test_that("normalize_ott_ids handles NA and vectors", {
  expect_equal(
    pkg_internal("normalize_ott_ids")(c(1, 2, NA)),
    c("1", "2", NA_character_)
  )
})
test_that("normalize_ott_ids warns on non-numeric input", {
  expect_warning(
    pkg_internal("normalize_ott_ids")(c("1", "abc", 3)),
    "NAs introduced"
  )
})

test_that("normalize_ott_ids handles prefixed, empty, and non-finite inputs", {
  norm <- pkg_internal("normalize_ott_ids")
  expect_warning(
    res_pref <- norm(c("10", "ott12345", "", NA_character_)),
    "NAs introduced"
  )
  expect_identical(
    res_pref,
    c("10", NA_character_, NA_character_, NA_character_)
  )
  expect_warning(
    res_nonfin <- norm(c(Inf, NaN, -Inf)),
    "NAs introduced"
  )
  expect_identical(res_nonfin, rep(NA_character_, 3L))
})

test_that("parse_numeric_clean and parse_integer_clean validate and coerce cleanly", {
  p_num <- pkg_internal("parse_numeric_clean")
  p_int <- pkg_internal("parse_integer_clean")

  expect_identical(p_num(numeric(0)), numeric(0))
  expect_identical(p_int(integer(0)), integer(0))

  expect_no_warning(
    num_ok <- p_num(factor(c("1.5", " 2e2 ", "", NA)), default = 0, min_val = 0)
  )
  expect_equal(num_ok, c(1.5, 200, 0, 0))

  expect_equal(
    p_num(c(0, 0.5, Inf, NaN, -1), default = 9, min_val = 0, strict_min = TRUE),
    c(9, 0.5, 9, 9, 9)
  )
  expect_equal(
    p_num(c(0, 0.5, -1), default = 9, min_val = 0, strict_min = FALSE),
    c(0, 0.5, 9)
  )

  expect_warning(
    bad_num <- p_num(
      c("10", "not_num", "20"),
      default = -1,
      warn_context = "ctx"
    ),
    "ctx: 1 non-numeric value\\(s\\) coerced to NA"
  )
  expect_equal(bad_num, c(10, -1, 20))

  expect_no_warning(
    int_ok <- p_int(c("4", " -2 ", "", "999999999999999", NA), default = 0L)
  )
  expect_identical(int_ok, c(4L, -2L, 0L, 0L, 0L))

  expect_warning(
    bad_int <- p_int(c("1", "ott2"), default = 0L, warn_context = "ictx"),
    "ictx: 1 non-integer value\\(s\\) coerced to NA"
  )
  expect_identical(bad_int, c(1L, 0L))
  expect_identical(p_int(factor(c("3", "4"))), c(3L, 4L))
  expect_error(p_num(list(1)), "Expected numeric")
  expect_error(p_int(list(1)), "Expected integer")
})
