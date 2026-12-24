# Halite

결정론적 격자 볼츠만 유체 및 기체 오토마톤 (Deterministic Lattice Boltzmann Fluid / Gas Automaton)

부동 소수점 비결정론(floating-point nondeterminism)을 완전히 배제하고 D2Q9 격자 볼츠만 방법(Lattice Boltzmann Method, LBM)을 정수 연산으로 구현한 2차원 유체역학 시뮬레이션 엔진입니다.

[English Documentation](README.md) • [Interactive WebAssembly Demo](https://omakasekim.github.io/halite/)

## 아키텍처

- 고정소수점 결정론: 속도 벡터와 입자 분포 함수를 Q16.16 고정소수점 정수 연산으로 이산화하여 x86_64, AArch64, WebAssembly 전 타깃에서 비트 단위로 동일한 시뮬레이션 프레임을 보장합니다.
- D2Q9 격자 스키마: 격자 셀당 9개의 속도 방향과 가중치를 계산하며, 복잡한 장애물 지오메트리를 위한 바운스백(bounce-back) 경계 조건을 제공합니다.
- 직접 캔버스 내보내기: 메모리 슬라이스를 HTML5 Canvas `putImageData()`와 직접 호환되는 RGBA 바이트 버퍼 형태로 즉시 내보내어 자바스크립트 글루 오버헤드를 최소화합니다.
- 자립형 WASM: 외부 C 런타임이나 임포트 없이 약 12 KB 크기의 자립형 WebAssembly 바이너리(`halite.wasm`)로 컴파일됩니다.

## 내보낸 WebAssembly API

```c
void halite_init(void);
void halite_reset(void);
void halite_step(void);
void halite_render(void);
void halite_set_obstacle(uint32_t x, uint32_t y, uint32_t is_solid);
uint8_t* halite_get_rgba_ptr(void);
uint32_t halite_get_width(void);
uint32_t halite_get_height(void);
```

## 빌드 및 테스트

```bash
# 단위 테스트 실행
zig build test

# 네이티브 바이너리 및 자립형 WASM 컴파일
zig build -Doptimize=ReleaseFast
```

## 미출시 변경 사항

- 와도(vorticity)가 벽과 장애물 옆, 주기 경계에서 실제의 절반 정도로 계산되던 문제를 고쳤습니다(PGM, VTK, WebAssembly 렌더 모드 1). 시뮬레이션 자체와 다이제스트는 그대로입니다.
- 첫 스텝 이전의 텔레메트리(`--steps 0`, WebAssembly 게터)가 0 대신 초기 상태를 보고합니다.
- `halite run`은 시뮬레이션 전에 출력 파일을 열어 잘못된 경로를 바로 알려 주며, 출력 오류의 원인을 표시합니다.
- 테스트: `zig build test` 35개.

## 0.3.0 변경 사항

- 성능: 스트리밍 단계에서 내부 셀(모든 경계에서 한 칸 이상 떨어진 셀)은 경계 검사 없이 미리 계산한 이웃 오프셋으로 처리합니다. 160 x 80 격자에서 `halite bench`가 약 29에서 약 37 MLUPS로 올랐습니다. 결과는 0.2.0과 비트 단위로 같습니다.
- 테스트: 0.2.0 다이제스트를 고정하는 회귀 테스트를 추가했습니다(`zig build test` 32개).

## 0.2.0 변경 사항

- 버그 수정: 0.1.0 솔버는 기본 워크벤치 설정에서 약 50스텝 안에 32비트 정수 오버플로가 발생했습니다(오른쪽 경계가 벽으로 막혀 있었고, 충돌 단계가 운동량을 보존하지 않았습니다). 이제 기본값은 열린 채널이며, 충돌 단계는 질량과 운동량을 정확히 보존합니다.
- 충돌 연산자: BGK 외에 TRT를 추가했습니다(매직 파라미터 기본값 3/16).
- 경계 조건: Zou-He 속도 입구(균일 또는 포물선 분포), Zou-He 압력 출구, 주기 경계, 닫힌 벽을 지원합니다. Guo 체적력도 지원합니다.
- 운동량 교환법으로 장애물의 항력과 양력을 측정하며, 항력 계수와 양력 계수를 출력합니다.
- CLI: `halite run`(`--json` 텔레메트리, PGM/VTK 필드 내보내기, PGM 장애물 가져오기), `halite bench`(MLUPS), `halite validate`(Poiseuille 해석해 비교, 정확한 보존, 운동량 수지, 거울 대칭, 채널 유량 검사).
- WebAssembly: 기존 내보내기는 이름, 시그니처, 의미가 그대로이며, 설정, 마스크 업로드, 렌더 모드, 힘, 다이제스트용 내보내기를 추가했습니다.
- 테스트: `zig build test`(31개), `./zig-out/bin/halite validate`, `node scripts/wasm_parity.mjs zig-out/bin/halite.wasm zig-out/bin/halite`.

## 라이선스

MIT License - Copyright (c) 2026 Jeong Hoon Kim
