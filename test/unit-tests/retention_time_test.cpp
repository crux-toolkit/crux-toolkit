#include <gtest/gtest.h>

#include <string>

#include "app/tide/spectrum_collection.h"
#include "model/SpectrumZState.h"
#include "util/RetentionTime.h"

// An unknown retention time must stay distinct from 0 and from NaN text
// that depends on the platform (#716, #752).

TEST(RetentionTimeTest, UnknownIsNotZero) {
  EXPECT_FALSE(RetentionTime::IsKnown(RetentionTime::Unknown()));
  EXPECT_TRUE(RetentionTime::IsKnown(0.0));
  EXPECT_TRUE(RetentionTime::IsKnown(209.166));
}

TEST(RetentionTimeTest, Write) {
  EXPECT_EQ(RetentionTime::ToString(RetentionTime::Unknown(), 4), "");
  EXPECT_EQ(RetentionTime::ToString(-RetentionTime::Unknown(), 4, "nan"), "nan");
  EXPECT_EQ(RetentionTime::ToString(RetentionTime::Unknown(), 4, "null"), "null");
  EXPECT_EQ(RetentionTime::ToString(0.0, 4), "0.0000");
  EXPECT_EQ(RetentionTime::ToString(209.166, 4, "nan"), "209.1660");
}

TEST(RetentionTimeTest, ReadUnknown) {
  for (const char* text : {"", " ", "\r", "nan", "NaN", "-nan", "null"}) {
    double rt = 1;
    EXPECT_TRUE(RetentionTime::TryParse(text, &rt)) << text;
    EXPECT_FALSE(RetentionTime::IsKnown(rt)) << text;
  }
}

TEST(RetentionTimeTest, ReadNumber) {
  double rt = 1;
  EXPECT_TRUE(RetentionTime::TryParse("0", &rt));
  EXPECT_EQ(rt, 0.0);
  EXPECT_TRUE(RetentionTime::TryParse("209.166\r", &rt));
  EXPECT_DOUBLE_EQ(rt, 209.166);
  EXPECT_TRUE(RetentionTime::TryParse("2.5e+01", &rt));
  EXPECT_DOUBLE_EQ(rt, 25.0);
}

TEST(RetentionTimeTest, OtherTextIsAnError) {
  for (const char* text : {"abc", "12.3x", "N/A", "1 2", "inf"}) {
    double rt;
    EXPECT_FALSE(RetentionTime::TryParse(text, &rt)) << text;
  }
}

TEST(RetentionTimeTest, ZStateStartsUnknown) {
  EXPECT_FALSE(RetentionTime::IsKnown(SpectrumZState().getRTime()));
}

// Spectrumrecords leave the rtime field out if it is unknown.
TEST(RetentionTimeTest, SpectrumRecordsRoundTrip) {
  Spectrum spectrum(1, 500.0);
  pb::Spectrum pb_spectrum;
  EXPECT_FALSE(spectrum.HasRTime());
  spectrum.FillPB(&pb_spectrum);
  EXPECT_FALSE(pb_spectrum.has_rtime());
  EXPECT_FALSE(Spectrum(pb_spectrum).HasRTime());

  spectrum.SetRTime(0.0);
  spectrum.FillPB(&pb_spectrum);
  EXPECT_TRUE(pb_spectrum.has_rtime());
  EXPECT_TRUE(Spectrum(pb_spectrum).HasRTime());
}

// Retention times are in minutes inside Crux (#753).
TEST(RetentionTimeTest, Seconds) {
  EXPECT_DOUBLE_EQ(RetentionTime::FromSeconds(644.634), 10.7439);
  EXPECT_DOUBLE_EQ(RetentionTime::ToSeconds(10.7439), 644.634);
  EXPECT_FALSE(RetentionTime::IsKnown(RetentionTime::FromSeconds(RetentionTime::Unknown())));
  EXPECT_FALSE(RetentionTime::IsKnown(RetentionTime::ToSeconds(RetentionTime::Unknown())));
}
