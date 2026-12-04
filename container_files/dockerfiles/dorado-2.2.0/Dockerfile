FROM ubuntu:22.04

RUN apt update && apt install -y --no-install-recommends wget ca-certificates gzip \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt
RUN wget https://cdn.oxfordnanoportal.com/software/analysis/dorado-2.2.0-linux-x64.tar.gz
RUN tar -xzf dorado-2.2.0-linux-x64.tar.gz
RUN rm dorado-2.2.0-linux-x64.tar.gz
ENV PATH="${PATH}:/opt/dorado-2.2.0-linux-x64/bin"
WORKDIR /
