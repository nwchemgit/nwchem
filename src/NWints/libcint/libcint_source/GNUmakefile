include ../../../config/makefile.h

libcint_install:
	./build_libcint.sh

LIB_TARGETS += libcint_install libcint-*.tar.gz libcint-src
  MAKEFLAGS = -j 2 --no-print-directory

include ../../../config/makelib.h

clean:
	@rm -rf libcint_install libcint-*.tar.gz libcint-src libcint_build dependencies
64_to_32 32_to_64:
	@echo No blas conversion done here
