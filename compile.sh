#!/usr/bin/env bash

rm -rf build gubser && mkdir -p build && cd build && cmake .. && make && make install; cd ..
