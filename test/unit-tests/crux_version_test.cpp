#include <gtest/gtest.h>

#include <string>

#include "util/crux-utils.h"

// dateFromCruxVersion() extracts the trailing YYYY-MM-DD from a Crux version
// string. Builds from a git clone or worktree have "<version>-<hash>-<date>";
// builds without git (e.g. the source package) have only "<version>", which
// used to make getDateFromCurxVersion() throw std::out_of_range (#755).

TEST(CruxVersionDateTest, DatedVersion) {
  EXPECT_EQ(dateFromCruxVersion("5.0.0-0f57aa5-2026-09-29"), "2026-09-29");
}

TEST(CruxVersionDateTest, PlainVersionHasNoDate) {
  EXPECT_EQ(dateFromCruxVersion("5.0.0"), "");
}

TEST(CruxVersionDateTest, EmptyVersionHasNoDate) {
  EXPECT_EQ(dateFromCruxVersion(""), "");
}

TEST(CruxVersionDateTest, HashWithoutDateHasNoDate) {
  EXPECT_EQ(dateFromCruxVersion("5.0.0-abcdef1"), "");
}

TEST(CruxVersionDateTest, DateOnly) {
  EXPECT_EQ(dateFromCruxVersion("2026-09-29"), "2026-09-29");
}

TEST(CruxVersionDateTest, TrailingTextIsNotADate) {
  EXPECT_EQ(dateFromCruxVersion("5.0.0-0f57aa5-2026-09-29-dirty"), "");
}

TEST(CruxVersionDateTest, CurrentBuildDoesNotThrow) {
  EXPECT_NO_THROW(getDateFromCurxVersion());
}
