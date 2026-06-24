#!/usr/bin/env bash


set -euo pipefail

BASE_URL="https://genedev.bionet.nsc.ru/ftp/_RawReads/2025-05-23MyGenetics"
ADAPTER="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
THREADS=4
GENOME_NAME="T2T_human"


SAMPLES=(
    MoPh7
    MoPh11
    MoPh14
    MoPh15
)

declare -A R1_FILES R2_FILES

R1_FILES[MoPh7]="Copy%20of%20MoPh7_S85_L001_R1_001.fastq.gz"
R2_FILES[MoPh7]="Copy%20of%20MoPh7_S85_L001_R2_001.fastq.gz"
R1_FILES[MoPh11]="Copy%20of%20MoPh11_S86_L001_R1_001.fastq.gz"
R2_FILES[MoPh11]="Copy%20of%20MoPh11_S86_L001_R2_001.fastq.gz"
R1_FILES[MoPh14]="Copy%20of%20MoPh14_S87_L001_R1_001.fastq.gz"
R2_FILES[MoPh14]="Copy%20of%20MoPh14_S87_L001_R2_001.fastq.gz"
R1_FILES[MoPh15]="Copy%20of%20MoPh15_S88_L001_R1_001.fastq.gz"
R2_FILES[MoPh15]="Copy%20of%20MoPh15_S88_L001_R2_001.fastq.gz"


download_sample() {
    local sample=$1
    local r1_file="${R1_FILES[$sample]}"
    local r2_file="${R2_FILES[$sample]}"
    local r1_local="data/raw/${sample}_R1.fastq.gz"
    local r2_local="data/raw/${sample}_R2.fastq.gz"
    
    if [ -z "${r1_file}" ] || [ -z "${r2_file}" ]; then
        log_error "Неизвестный образец: ${sample}"
        return 1
    fi
    
    mkdir -p data/raw
    
    if [ ! -f "${r1_local}" ]; then
        log_info "Скачивание R1 для ${sample}..."
        if ! wget --no-check-certificate -q --show-progress -O "${r1_local}" "${BASE_URL}/${r1_file}"; then
            log_error "Не удалось скачать ${r1_file}"
            return 1
        fi

    
    if [ ! -f "${r2_local}" ]; then
        log_info "Скачивание R2 для ${sample}..."
        if ! wget --no-check-certificate -q --show-progress -O "${r2_local}" "${BASE_URL}/${r2_file}"; then
            log_error "Не удалось скачать ${r2_file}"
            return 1
        fi

}

run_fastqc() {
    local sample=$1
    local r1="data/raw/${sample}_R1.fastq.gz"
    local r2="data/raw/${sample}_R2.fastq.gz"
    local output_dir="results/fastqc_raw"
    
    mkdir -p "${output_dir}"
    
    if [ -f "${output_dir}/${sample}_R1_fastqc.html" ] && [ -f "${output_dir}/${sample}_R2_fastqc.html" ]; then
        log_info "FastQC для ${sample} уже выполнен"
        return 0
    fi
    
}

run_cutadapt() {
    local sample=$1
    local r1="data/raw/${sample}_R1.fastq.gz"
    local r2="data/raw/${sample}_R2.fastq.gz"
    local t1="data/trimmed/${sample}_R1.trimmed.fastq.gz"
    local t2="data/trimmed/${sample}_R2.trimmed.fastq.gz"
    local log_file="results/cutadapt/${sample}.cutadapt.log"
    
    mkdir -p data/trimmed results/cutadapt
    
    if [ -f "${t1}" ] && [ -f "${t2}" ]; then
        log_info "Trimmed файлы для ${sample} уже существуют"
        return 0
    fi
    
    if [ ! -s "${r1}" ] || [ ! -s "${r2}" ]; then
        log_error "Входные файлы для ${sample} пустые или отсутствуют"
        return 1
    fi
    
    if ! cutadapt \
        -q 20 \
        -m 70 \
        -a "${ADAPTER}" \
        -o "${t1}" \
        -p "${t2}" \
        "${r1}" \
        "${r2}" \
        > "${log_file}" 2>&1; then
        log_error "cutadapt для ${sample} завершился с ошибкой. Смотрите лог: ${log_file}"
        return 1
    fi
    
    if grep -q "Pairs written (passing filters)" "${log_file}"; then
        grep "Pairs written (passing filters)" "${log_file}"
    fi
}

prepare_juicer() {
    local sample=$1
    local sample_dir="data/juicer/${sample}"
    local fastq_dir="${sample_dir}/fastq"
    local trimmed_r1="data/trimmed/${sample}_R1.trimmed.fastq.gz"
    local trimmed_r2="data/trimmed/${sample}_R2.trimmed.fastq.gz"
    
    mkdir -p "${fastq_dir}"
    
    local abs_trimmed_r1=$(realpath "${trimmed_r1}")
    local abs_trimmed_r2=$(realpath "${trimmed_r2}")
    
    if [ ! -L "${fastq_dir}/${sample}_R1.fastq.gz" ] || [ "$(readlink -f "${fastq_dir}/${sample}_R1.fastq.gz")" != "${abs_trimmed_r1}" ]; then
        ln -sf "${abs_trimmed_r1}" "${fastq_dir}/${sample}_R1.fastq.gz"
    fi
    
    if [ ! -L "${fastq_dir}/${sample}_R2.fastq.gz" ] || [ "$(readlink -f "${fastq_dir}/${sample}_R2.fastq.gz")" != "${abs_trimmed_r2}" ]; then
        ln -sf "${abs_trimmed_r2}" "${fastq_dir}/${sample}_R2.fastq.gz"
    fi
    
}

run_juicer() {
    local sample=$1
    local sample_dir="data/juicer/${sample}"
    local hic_file="${sample_dir}/aligned/inter_30.hic"
    local output_hic="results/hic/${sample}.inter_30.hic"
    
    mkdir -p results/hic
    
    if [ -f "${output_hic}" ]; then
        log_info ".hic файл для ${sample} уже существует: ${output_hic}"
        return 0
    fi
    
    local current_dir=$(pwd)
    

    if ! bash "${current_dir}/tools/juicer/scripts/juicer.sh" \
        -D "${current_dir}/tools/juicer" \
        -d "${current_dir}/data/juicer/${sample}" \
        -g "${GENOME_NAME}" \
        -z "${current_dir}/data/reference/${GENOME_NAME}.fna" \
        -p "${current_dir}/data/reference/chrom.sizes" \
        -y "${current_dir}/data/reference/restriction_sites_DpnII.txt" \
        -s DpnII \
        -t "${THREADS}" \
        2>&1 | tee "data/juicer/${sample}/juicer.log"; then
        log_error "Juicer для ${sample} завершился с ошибкой!"
        log_error "Смотрите лог: data/juicer/${sample}/juicer.log"
        return 1
    fi
    
}

process_sample() {
    local sample=$1


    if ! download_sample "${sample}"; then
        log_error "Пропуск ${sample} из-за ошибки скачивания"
        return 1
    fi
    
    if ! run_fastqc "${sample}"; then
        log_error "Пропуск ${sample} из-за ошибки FastQC"
        return 1
    fi
    
    if ! run_cutadapt "${sample}"; then
        log_error "Пропуск ${sample} из-за ошибки cutadapt"
        return 1
    fi
    
    if ! prepare_juicer "${sample}"; then
        log_error "Пропуск ${sample} из-за ошибки подготовки Juicer"
        return 1
    fi
    
    if ! run_juicer "${sample}"; then
        log_error "Пропуск ${sample} из-за ошибки Juicer"
        return 1
    fi
    
}

check_results() {
    
    local all_ok=true
    local total_size=0
    
    for sample in "${SAMPLES[@]}"; do
        local hic_file="results/hic/${sample}.inter_30.hic"
        if [ -f "${hic_file}" ]; then
            local size=$(du -h "${hic_file}" | cut -f1)
            local size_bytes=$(du -b "${hic_file}" | cut -f1)
            total_size=$((total_size + size_bytes))
            log_success "${sample}: ${hic_file} (${size})"
        else
            log_error "${sample}: .hic файл НЕ НАЙДЕН!"
            all_ok=false
        fi
    done
    

    echo ""
    log_info "Статистика cutadapt:"
    for sample in "${SAMPLES[@]}"; do
        local log_file="results/cutadapt/${sample}.cutadapt.log"
        if [ -f "${log_file}" ]; then
            echo -n "  ${sample}: "
            grep "Pairs written (passing filters)" "${log_file}" | awk '{print $1, $2, $3}' || echo "данные не найдены"
        fi
    done
}

main() {
   
    mkdir -p data/raw data/trimmed data/reference results/fastqc_raw results/cutadapt results/hic
    
    local failed_samples=()
    local total=${#SAMPLES[@]}
    local current=0
    
    for sample in "${SAMPLES[@]}"; do
        current=$((current + 1))
        log_info "Прогресс: ${current}/${total}"
        if ! process_sample "${sample}"; then
            failed_samples+=("${sample}")
        fi
    done

}