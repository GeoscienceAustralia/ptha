#!/bin/bash

file_write=historic_wa_tsunamis.mp4

ln -s ../sumatra_2004/stage/sumatra_2004.mp4 .
ln -s ../sumatra_2005/stage/sumatra_2005.mp4 .
ln -s ../java_2006/stage/java_2006.mp4 .

ffmpeg -f concat -safe 0 -i input_movie_files.txt -c copy $file_write

rm sumatra_2004.mp4
rm sumatra_2005.mp4
rm java_2006.mp4
