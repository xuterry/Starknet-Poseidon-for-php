<?php

class Poseidon
{

    // StarkNet 使用的 Poseidon 参数 
    static $PRIME = '';
    
    // S-box 指数
    static $ALPHA = 3;
    // 完整轮数
    static $ROUNDS_FULL = 8;
    // 部分轮数
    static $ROUNDS_PARTIAL = 83;
    // 吸收率（每轮处理 2 个元素）
    static $RATE = 2;

    static function hash(...$inputs)
    {
        /**
         * StarkNet 风格的 Poseidon 哈希，支持 0 个或多个输入
         */
        isset($inputs[0]) && is_array($inputs[0]) && $inputs = $inputs[0];
        $inputs[] = 1;
        self::$PRIME = gmp_init('800000000000011000000000000000000000000000000000000000000000001', 16); // 2^251 + 17*2^192 + 1
        // 初始化状态（3 个元素：2 个用于吸收，1 个用于容量） 
        $state = [
            gmp_init(0),
            gmp_init(0),
            gmp_init(0)
        ];
        // MDS 矩阵
        $MDS_MATRIX = [
            [
                gmp_init('3', 16),
                gmp_init('1', 16),
                gmp_init('1', 16)
            ],
            [
                gmp_init('1', 16),
                gmp_init('-1'),
                gmp_init(1, 16)
            ],
            [
                gmp_init('1', 16),
                gmp_init('1', 16),
                gmp_init('-2')
            ]
        ];
        // 轮常数
        $ROUND_CONSTANTS = [];
        for ($i = 0; $i < (self::$ROUNDS_FULL + self::$ROUNDS_PARTIAL); $i ++) {
            for ($j = 0; $j < 3; $j ++) {
                $char = gmp_init(hash('sha256', 'Hades' . ($i * 3 + $j)), 16);
                $ROUND_CONSTANTS[] = gmp_mod($char, self::$PRIME);
            }
        }
        // 吸收阶段（按 self::$RATE=2 分组处理）
        for ($i = 0; $i < count($inputs); $i += self::$RATE) {
            // 加载输入块（不足补 0）
            $block = array_slice($inputs, $i, self::$RATE);
            while (count($block) < self::$RATE) {
                $block[] = gmp_init(0);
            }
            
            // 合并到状态
            for ($j = 0; $j < self::$RATE; $j ++) {
                $state[$j] = gmp_mod(gmp_add($state[$j], $block[$j]), self::$PRIME);
            }
            
            // 应用置换函数（完整轮 + 部分轮）
            $state = self::poseidon_permutation($state, $ROUND_CONSTANTS, $MDS_MATRIX);
        }
        // 返回哈希值（取第一个状态元素）
        return gmp_strval($state[0], 16);
    }

    static function poseidon_permutation($state, $ROUND_CONSTANTS, $MDS_MATRIX)
    {
        /**
         * Poseidon 置换函数（完整轮 + 部分轮）
         */
        // 完整轮（所有元素 S-box）
        for ($r = 0; $r < self::$ROUNDS_FULL / 2; $r ++) {
            $state = self::full_round($state, $r, $ROUND_CONSTANTS, $MDS_MATRIX);
        }
        // 部分轮（仅一个元素 S-box）
        for ($r = self::$ROUNDS_FULL / 2; $r < self::$ROUNDS_FULL / 2 + self::$ROUNDS_PARTIAL; $r ++) {
            $state = self::partial_round($state, $r, $ROUND_CONSTANTS, $MDS_MATRIX);
        }
        // 完整轮（所有元素 S-box）
        for ($r = self::$ROUNDS_FULL / 2 + self::$ROUNDS_PARTIAL; $r < self::$ROUNDS_FULL + self::$ROUNDS_PARTIAL; $r ++) {
            $state = self::full_round($state, $r, $ROUND_CONSTANTS, $MDS_MATRIX);
        }
        return $state;
    }

    static function full_round($state, $round_idx, $ROUND_CONSTANTS, $MDS_MATRIX)
    {
        /**
         * 完整轮：所有元素 S-box
         */
        
        // 1. AddRoundConstants
        for ($i = 0; $i < count($state); $i ++) {
            $state[$i] = gmp_mod(gmp_add($state[$i], $ROUND_CONSTANTS[$round_idx * count($state) + $i]), self::$PRIME);
        }
        // 2. S-box（x^5）
        for ($i = 0; $i < count($state); $i ++) {
            $state[$i] = gmp_powm($state[$i], self::$ALPHA, self::$PRIME);
        }
        // 3. MDS 矩阵乘法
        $new_state = array_fill(0, count($state), gmp_init(0));
        for ($i = 0; $i < count($state); $i ++) {
            for ($j = 0; $j < count($state); $j ++) {
                $new_state[$i] = gmp_add($new_state[$i], gmp_mul($state[$j], $MDS_MATRIX[$i][$j]));
            }
            $new_state[$i] = gmp_mod($new_state[$i], self::$PRIME);
        }
        return $new_state;
    }

    static function partial_round($state, $round_idx, $ROUND_CONSTANTS, $MDS_MATRIX)
    {
        /**
         * 部分轮：指定一个元素 S-box
         */
        
        // 1. AddRoundConstants
        for ($i = 0; $i < count($state); $i ++) {
            $state[$i] = gmp_mod(gmp_add($state[$i], $ROUND_CONSTANTS[$round_idx * count($state) + $i]), self::$PRIME);
        }
        
        // 2. 仅第3个元素 S-box
        $state[2] = gmp_powm($state[2], self::$ALPHA, self::$PRIME);
        
        // 3. MDS 矩阵乘法
        $new_state = array_fill(0, count($state), gmp_init(0));
        for ($i = 0; $i < count($state); $i ++) {
            for ($j = 0; $j < count($state); $j ++) {
                $new_state[$i] = gmp_add($new_state[$i], gmp_mul($state[$j], $MDS_MATRIX[$i][$j]));
            }
            $new_state[$i] = gmp_mod($new_state[$i], self::$PRIME);
        }
        
        return $new_state;
    }
}
?>