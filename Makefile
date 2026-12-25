CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
HEADERS := $(wildcard src/*.hpp)
.PHONY: demo test clean

demo: build/sim
	cd build && ./sim

build/sim: src/demo.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

clean:
	rm -rf build

build/contact_test: tests/contact.cpp $(HEADERS)
	mkdir -p build
	$(CXX) $(CXXFLAGS) $< -o $@

test: build/contact_test demo
	./build/contact_test
	python3 tests/check.py
